// ppgalg.cpp 鈥?faithful C++ port of pyPPG v1.0.73 core pipeline (AGPL-3.0)
// Ported for personal research use.
#include "xyshare/algorithms/ppg/PulseMorphology.h"

#include <cmath>
#include <algorithm>
#include <numeric>
#include <cfloat>
#include <cstdio>

namespace ppg {

static const double PI = 3.14159265358979323846;

// ============================================================
// basic stats
// ============================================================
double mean(const std::vector<double>& v) {
    if (v.empty()) return std::nan("");
    return std::accumulate(v.begin(), v.end(), 0.0) / (double)v.size();
}
double stddev_pop(const std::vector<double>& v) {
    double m = mean(v);
    double s = 0.0;
    for (double x : v) s += (x - m) * (x - m);
    return std::sqrt(s / (double)v.size());
}
double median(std::vector<double> v) {
    if (v.empty()) return std::nan("");
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    if (n % 2) return v[n / 2];
    return 0.5 * (v[n / 2 - 1] + v[n / 2]);
}
double percentile(std::vector<double> v, double q) {
    if (v.empty()) return std::nan("");
    std::sort(v.begin(), v.end());
    double rank = q / 100.0 * (double)(v.size() - 1);
    size_t lo = (size_t)std::floor(rank);
    size_t hi = (size_t)std::ceil(rank);
    double frac = rank - std::floor(rank);
    if (lo == hi) return v[lo];
    return v[lo] + frac * (v[hi] - v[lo]);
}
double skew_bc(const std::vector<double>& v) {
    double n = (double)v.size();
    if (n < 3) return std::nan("");
    double m = mean(v);
    double m2 = 0, m3 = 0;
    for (double x : v) { double d = x - m; m2 += d * d; m3 += d * d * d; }
    m2 /= n; m3 /= n;
    if (m2 == 0) return std::nan("");
    return std::sqrt(n * (n - 1)) / (n - 2) * (m3 / std::pow(m2, 1.5));
}
double kurtosis_bc(const std::vector<double>& v) {
    double n = (double)v.size();
    if (n < 4) return std::nan("");
    double m = mean(v);
    double m2 = 0, m4 = 0;
    for (double x : v) { double d = x - m; m2 += d * d; m4 += d * d * d * d; }
    m2 /= n; m4 /= n;
    if (m2 == 0) return std::nan("");
    double g2 = (n * (n + 1)) / ((n - 1) * (n - 2) * (n - 3)) * (m4 / (m2 * m2) - 3.0)
                + 6.0 * (n - 1) / ((n - 2) * (n - 3));
    return g2;
}
double mad(const std::vector<double>& v) {
    double m = mean(v);
    double s = 0;
    for (double x : v) s += std::fabs(x - m);
    return s / (double)v.size();
}

std::vector<double> gradient(const std::vector<double>& x) {
    int n = (int)x.size();
    std::vector<double> g(n, 0.0);
    if (n < 2) return g;
    g[0] = x[1] - x[0];
    g[n - 1] = x[n - 1] - x[n - 2];
    for (int i = 1; i < n - 1; ++i) g[i] = (x[i + 1] - x[i - 1]) / 2.0;
    return g;
}
std::vector<double> blackman(int n) {
    std::vector<double> w(n);
    if (n < 2) { for (int i=0;i<n;++i) w[i]=1.0; return w; }
    for (int i = 0; i < n; ++i)
        w[i] = 0.42 - 0.5 * std::cos(2 * PI * i / (n - 1)) + 0.08 * std::cos(4 * PI * i / (n - 1));
    return w;
}
std::vector<double> detrend_constant(const std::vector<double>& x) {
    double m = mean(x);
    std::vector<double> y(x.size());
    for (size_t i = 0; i < x.size(); ++i) y[i] = x[i] - m;
    return y;
}

// ============================================================
// FFT (Bluestein, arbitrary length)
// ============================================================
static void fft_pow2(std::vector<std::complex<double>>& a, bool invert) {
    int n = (int)a.size();
    if (n <= 1) return;
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        // numpy convention: forward e^{-i}, inverse e^{+i}
        double ang = 2 * PI / len * (invert ? 1 : -1);
        std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            std::complex<double> w(1, 0);
            for (int j = 0; j < len / 2; ++j) {
                std::complex<double> u = a[i + j];
                std::complex<double> v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
    if (invert) for (auto& x : a) x /= (double)n;
}

// Bluestein's algorithm for arbitrary-length FFT (matches scipy/numpy).
// Forward DFT (e^{-i}): X_k = e^{-i*pi*k^2/N} * sum_n (x_n e^{-i*pi*n^2/N}) e^{+i*pi*(k-n)^2/N}
static void fft_bluestein(std::vector<std::complex<double>>& a, bool invert) {
    int n = (int)a.size();
    if (n == 0) return;
    if ((n & (n - 1)) == 0) { fft_pow2(a, invert); return; }
    if (invert) for (auto& v : a) v = std::conj(v);   // ifft(x) = conj(fft(conj(x)))/n
    int M = 1;
    while (M < 2 * n - 1) M <<= 1;
    std::vector<std::complex<double>> chirp(n), a_f(M, 0), b_f(M, 0);
    for (int i = 0; i < n; ++i) {
        double t = PI * (double)(i * i) / (double)n;
        std::complex<double> c(std::cos(t), std::sin(t)); // e^{+i*pi*i^2/n} (kernel)
        chirp[i] = c;
        b_f[i] = c;      // m = 0..n-1
        if (i > 0) b_f[M - i] = c; // m = -i at the tail of the padded array
    }
    for (int i = 0; i < n; ++i) a_f[i] = a[i] * std::conj(chirp[i]); // x * e^{-i*pi*n^2/N}
    fft_pow2(a_f, false);
    fft_pow2(b_f, false);
    for (int i = 0; i < M; ++i) a_f[i] *= b_f[i];
    fft_pow2(a_f, true);
    for (int i = 0; i < n; ++i) a[i] = a_f[i] * std::conj(chirp[i]); // * e^{-i*pi*k^2/N}
    if (invert) {
        for (auto& v : a) v = std::conj(v);
        for (auto& v : a) v /= (double)n;
    }
}

static void fft(std::vector<std::complex<double>>& a, bool invert) {
    fft_bluestein(a, invert);
}

// ============================================================
// filters
// ============================================================

// complex polynomial helpers, ascending order (index 0 = constant term)
typedef std::vector<std::complex<double>> CPoly;
static CPoly polyMul(const CPoly& a, const CPoly& b) {
    if (a.empty() || b.empty()) return {};
    CPoly r(a.size() + b.size() - 1, std::complex<double>(0, 0));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j)
            r[i + j] += a[i] * b[j];
    return r;
}
static CPoly polyAdd(const CPoly& a, const CPoly& b) {
    CPoly r(std::max(a.size(), b.size()), std::complex<double>(0, 0));
    for (size_t i = 0; i < a.size(); ++i) r[i] += a[i];
    for (size_t i = 0; i < b.size(); ++i) r[i] += b[i];
    return r;
}
static CPoly polyScale(const CPoly& a, std::complex<double> s) {
    CPoly r(a.size());
    for (size_t i = 0; i < a.size(); ++i) r[i] = a[i] * s;
    return r;
}
static CPoly polyPow(const CPoly& a, int p) {
    CPoly r(1, std::complex<double>(1, 0));
    for (int k = 0; k < p; ++k) r = polyMul(r, a);
    return r;
}
// substitute s = num/den into polynomial p(deg d): returns sum c_k num^k den^(d-k)
static CPoly polySubst(const CPoly& p, const CPoly& num, const CPoly& den) {
    int d = (int)p.size() - 1;
    CPoly r(1, std::complex<double>(0, 0));
    for (int k = 0; k <= d; ++k) {
        CPoly term = polyScale(polyMul(polyPow(num, k), polyPow(den, d - k)), p[k]);
        r = polyAdd(r, term);
    }
    return r;
}

// Chebyshev type-II analog lowpass prototype (order N, rs dB). Returns monic A_p and B_p.
static void cheby2_prototype(int N, double rs, CPoly& B, CPoly& A) {
    double eps = 1.0 / std::sqrt(std::pow(10.0, rs / 10.0) - 1.0);
    double beta = std::asinh(1.0 / eps) / (double)N;
    std::vector<std::complex<double>> poles, zeros;
    for (int k = 1; k <= N; ++k) {
        double th = (2.0 * k - 1.0) * PI / (2.0 * N);
        std::complex<double> pI(-std::sinh(beta) * std::sin(th),
                                std::cosh(beta) * std::cos(th));
        poles.push_back(std::complex<double>(1.0, 0.0) / pI);
        double c = std::cos(th);
        if (std::fabs(c) > 1e-12)
            zeros.push_back(std::complex<double>(0.0, 1.0 / c));
    }
    A.assign(1, std::complex<double>(1, 0));
    for (auto& p : poles) { CPoly f = { -p, std::complex<double>(1, 0) }; A = polyMul(A, f); }
    B.assign(1, std::complex<double>(1, 0));
    for (auto& z : zeros) { CPoly f = { -z, std::complex<double>(1, 0) }; B = polyMul(B, f); }
    std::complex<double> prodA(1, 0), prodB(1, 0);
    for (auto& p : poles) prodA *= (-p);
    for (auto& z : zeros) prodB *= (-z);
    B = polyScale(B, prodA / prodB); // H(0) = 1
}

// analog cheby2 bandpass numerator only (def_bandpass); a is discarded by pyPPG.
// Returns coefficients in ASCENDING power order of s.
std::vector<double> cheby2_analog_bandpass_num(int order, double rs,
                                               double wl_rad, double wh_rad) {
    CPoly Bp, Ap;
    cheby2_prototype(order, rs, Bp, Ap);
    int N = order;
    double w0 = std::sqrt(wl_rad * wh_rad);
    double Bw = wh_rad - wl_rad;
    CPoly num = { std::complex<double>(w0 * w0, 0), std::complex<double>(0, 0),
                  std::complex<double>(1, 0) };                     // s^2 + w0^2
    CPoly den = { std::complex<double>(0, 0), std::complex<double>(Bw, 0) }; // Bw*s
    int M = (int)Bp.size() - 1;
    CPoly Bsum(1, std::complex<double>(0, 0));
    for (int k = 0; k <= M; ++k)
        Bsum = polyAdd(Bsum, polyScale(polyMul(polyPow(num, k), polyPow(den, M - k)), Bp[k]));
    CPoly Bband = polyMul(den, Bsum);
    CPoly Aband(1, std::complex<double>(0, 0));
    for (int k = 0; k <= N; ++k)
        Aband = polyAdd(Aband, polyScale(polyMul(polyPow(num, k), polyPow(den, N - k)), Ap[k]));
    double lead = Aband.empty() ? 1.0 : Aband.back().real();
    Bband = polyScale(Bband, std::complex<double>(1.0 / lead, 0));
    std::vector<double> b(Bband.size());
    for (size_t i = 0; i < Bband.size(); ++i) b[i] = Bband[i].real();
    return b; // ascending
}

// digital cheby2 bandpass (scipy.signal.cheby2 equivalent); returns b,a in
// DESCENDING power order of z (as scipy does).
// Replicates scipy iirfilter: cheb2ap prototype -> prewarp -> lp2bp_zpk ->
// bilinear_zpk(fs=2) -> zpk2tf.  Verified to match scipy coefficients exactly.
static void cheb2ap_cpp(int N, double rs, std::vector<std::complex<double>>& z,
                        std::vector<std::complex<double>>& p, double& k) {
    double de = 1.0 / std::sqrt(std::pow(10.0, 0.1 * rs) - 1.0);
    double mu = std::asinh(1.0 / de) / N;
    std::vector<int> m;
    if (N % 2) {
        for (int v = -N + 1; v < 0; v += 2) m.push_back(v);
        for (int v = 2; v < N; v += 2) m.push_back(v);
    } else {
        for (int v = -N + 1; v < N; v += 2) m.push_back(v);
    }
    // 奇数阶有N个极点、N-1个有限零点，不能按零点个数分配极点。
    z.resize(m.size()); p.resize(N);
    for (size_t i = 0; i < m.size(); ++i) {
        double s = std::sin(m[i] * PI / (2.0 * N));
        z[i] = std::complex<double>(0.0, 1.0 / s); // -conj(1j/sin)
    }
    int idx = 0;
    for (int v = -N + 1; v < N; v += 2) {
        double ang = PI * v / (2.0 * N);
        std::complex<double> pp = -std::exp(std::complex<double>(0.0, ang));
        std::complex<double> w(std::sinh(mu) * pp.real(), std::cosh(mu) * pp.imag());
        p[idx] = 1.0 / w;
        ++idx;
    }
    std::complex<double> pn(1, 0), zn(1, 0);
    for (auto& q : p) pn *= -q;
    for (auto& q : z) zn *= -q;
    k = (pn / zn).real();
}
static std::vector<std::complex<double>> poly_from_roots(
    const std::vector<std::complex<double>>& r) {
    std::vector<std::complex<double>> asc(1, std::complex<double>(1, 0));
    for (auto& root : r) {
        std::vector<std::complex<double>> nxt(asc.size() + 1, std::complex<double>(0, 0));
        for (size_t i = 0; i < asc.size(); ++i) {
            nxt[i] -= root * asc[i];
            nxt[i + 1] += asc[i];
        }
        asc = nxt;
    }
    std::vector<std::complex<double>> desc(asc.size());
    for (size_t i = 0; i < asc.size(); ++i) desc[i] = asc[asc.size() - 1 - i];
    return desc;
}
void cheby2_bandpass(int order, double rs, double fL, double fH, double fs,
                     std::vector<double>& b, std::vector<double>& a) {
    double wnl = 2.0 * fL / fs, wnh = 2.0 * fH / fs;   // normalized to Nyquist
    double fsd = 2.0;
    double wl = 2.0 * fsd * std::tan(PI * wnl / fsd);  // prewarp
    double wh = 2.0 * fsd * std::tan(PI * wnh / fsd);
    double bw = wh - wl;
    double wo = std::sqrt(wl * wh);
    std::vector<std::complex<double>> z0, p0, zb, pb, zz, pz;
    double k0, kb, kz;
    cheb2ap_cpp(order, rs, z0, p0, k0);
    // lp2bp_zpk
    {
        int degree = (int)p0.size() - (int)z0.size();
        for (auto& q : z0) {
            std::complex<double> zl = q * bw / 2.0;
            std::complex<double> t = std::sqrt(zl * zl - wo * wo);
            zb.push_back(zl + t); zb.push_back(zl - t);
        }
        for (auto& q : p0) {
            std::complex<double> pl = q * bw / 2.0;
            std::complex<double> t = std::sqrt(pl * pl - wo * wo);
            pb.push_back(pl + t); pb.push_back(pl - t);
        }
        for (int i = 0; i < degree; ++i) zb.push_back(std::complex<double>(0, 0));
        kb = k0 * std::pow(bw, degree);
    }
    // bilinear_zpk(fs=2)
    {
        int degree = (int)pb.size() - (int)zb.size();
        double fs2 = 2.0 * fsd;
        for (auto& q : zb) zz.push_back((fs2 + q) / (fs2 - q));
        for (auto& q : pb) pz.push_back((fs2 + q) / (fs2 - q));
        for (int i = 0; i < degree; ++i) zz.push_back(std::complex<double>(-1, 0));
        std::complex<double> num(1, 0), den(1, 0);
        for (auto& q : zb) num *= (fs2 - q);
        for (auto& q : pb) den *= (fs2 - q);
        kz = kb * (num / den).real();
    }
    std::vector<std::complex<double>> Bd = poly_from_roots(zz);
    std::vector<std::complex<double>> Ad = poly_from_roots(pz);
    b.assign(Bd.size(), 0.0);
    a.assign(Ad.size(), 0.0);
    for (size_t i = 0; i < Bd.size(); ++i) b[i] = (kz * Bd[i]).real();
    for (size_t i = 0; i < Ad.size(); ++i) a[i] = Ad[i].real();
    // normalize a[0] = 1 (should already be monic)
    if (!a.empty() && a[0] != 0.0) {
        double s0 = a[0];
        for (auto& v : b) v /= s0;
        for (auto& v : a) v /= s0;
    }
}

// ---------- lfilter (scipy, transposed direct form II) ----------
static void solve_linear(std::vector<std::vector<double>>& A, std::vector<double>& b) {
    int n = (int)A.size();
    for (int col = 0; col < n; ++col) {
        int piv = col;
        for (int r = col + 1; r < n; ++r)
            if (std::fabs(A[r][col]) > std::fabs(A[piv][col])) piv = r;
        if (std::fabs(A[piv][col]) < 1e-300) continue;
        std::swap(A[col], A[piv]); std::swap(b[col], b[piv]);
        double d = A[col][col];
        for (int c = 0; c < n; ++c) A[col][c] /= d;
        b[col] /= d;
        for (int r = 0; r < n; ++r) {
            if (r == col) continue;
            double fct = A[r][col];
            for (int c = 0; c < n; ++c) A[r][c] -= fct * A[col][c];
            b[r] -= fct * b[col];
        }
    }
}

// scipy.signal.lfilter_zi
static std::vector<double> lfilter_zi(const std::vector<double>& b0,
                                      const std::vector<double>& a0) {
    std::vector<double> a = a0, b = b0;
    double a0v = a[0];
    for (auto& v : a) v /= a0v;
    for (auto& v : b) v /= a0v;
    int n = (int)std::max(a.size(), b.size());
    a.resize(n, 0.0); b.resize(n, 0.0);
    int m = n - 1;
    if (m <= 0) return {};
    // IminusA = I - companion(a).T
    // companion(a).T: column 0 = -a[1..m]; superdiagonal (j==i+1) = 1
    std::vector<std::vector<double>> A(m, std::vector<double>(m, 0.0));
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) {
            double c = 0.0;
            if (j == 0) c = -a[i + 1];        // column 0: -a[i+1]
            if (j == i + 1) c = 1.0;          // superdiagonal: 1
            A[i][j] = (i == j ? 1.0 : 0.0) - c;
        }
    std::vector<double> B(m);
    for (int j = 0; j < m; ++j) B[j] = b[j + 1] - a[j + 1] * b[0];
    solve_linear(A, B);
    return B;
}

// scipy.signal.lfilter (1-D), transposed direct form II, with initial state
static std::vector<double> lfilter(const std::vector<double>& b0,
                                   const std::vector<double>& a0,
                                   const std::vector<double>& x,
                                   const std::vector<double>& zi,
                                   std::vector<double>* zf = nullptr) {
    std::vector<double> a = a0, b = b0;
    double a0v = a[0];
    for (auto& v : a) v /= a0v;
    for (auto& v : b) v /= a0v;
    int n = (int)std::max(a.size(), b.size());
    a.resize(n, 0.0); b.resize(n, 0.0);
    int order = n - 1;
    std::vector<double> state = zi;
    if ((int)state.size() < order) state.resize(order, 0.0);
    int N = (int)x.size();
    std::vector<double> y(N, 0.0);
    // 单点滑动平均等零阶滤波没有状态，不能访问空state[0]。
    if (order == 0) {
        for (int i = 0; i < N; ++i) y[i] = b[0] * x[i];
        if (zf) *zf = state;
        return y;
    }
    for (int i = 0; i < N; ++i) {
        y[i] = b[0] * x[i] + state[0];
        for (int k = 0; k < order - 1; ++k)
            state[k] = b[k + 1] * x[i] - a[k + 1] * y[i] + state[k + 1];
        if (order - 1 >= 0)
            state[order - 1] = b[order] * x[i] - a[order] * y[i];
    }
    if (zf) *zf = state;
    return y;
}

// ---------- filtfilt (scipy, method='pad', padtype='odd') ----------
std::vector<double> filtfilt(const std::vector<double>& b,
                             const std::vector<double>& a,
                             const std::vector<double>& x) {
    int n = (int)x.size();
    if (n == 0) return {};
    int edge = 3 * (int)std::max(a.size(), b.size());
    if (edge > n - 1) edge = n - 1;
    if (edge < 0) edge = 0;
    // odd extension padding (scipy odd_ext)
    std::vector<double> ext(n + 2 * edge);
    for (int i = 0; i < edge; ++i)
        ext[i] = 2.0 * x[0] - x[edge - i];
    for (int i = 0; i < n; ++i) ext[edge + i] = x[i];
    for (int i = 0; i < edge; ++i)
        ext[edge + n + i] = 2.0 * x[n - 1] - x[n - 2 - i];

    std::vector<double> zi = lfilter_zi(b, a);
    double x0 = ext[0];
    std::vector<double> zi0 = zi;
    for (auto& v : zi0) v *= x0;
    std::vector<double> y = lfilter(b, a, ext, zi0);
    double y0 = y.back();
    std::vector<double> zi1 = zi;
    for (auto& v : zi1) v *= y0;
    std::reverse(y.begin(), y.end());
    y = lfilter(b, a, y, zi1);
    std::reverse(y.begin(), y.end());
    // trim symmetric: y[edge : edge+n]
    std::vector<double> out(n);
    for (int i = 0; i < n; ++i) out[i] = y[edge + i];
    return out;
}

// ---------- resample (scipy.signal.resample, real-input path) ----------
std::vector<double> resample(const std::vector<double>& x, int num) {
    int Nx = (int)x.size();
    if (num == Nx) return x;
    if (num <= 0) return {};
    std::vector<std::complex<double>> X(Nx);
    for (int i = 0; i < Nx; ++i) X[i] = std::complex<double>(x[i], 0.0);
    fft(X, false);
    std::vector<std::complex<double>> Y(num, std::complex<double>(0, 0));
    int N = std::min(num, Nx);
    int nyq = N / 2 + 1;                 // slice index that includes Nyquist
    int nc = std::min(nyq, num);
    for (int i = 0; i < nc; ++i) Y[i] = X[i];   // positive freqs (+Nyquist)
    int nneg = N - nyq;                  // negative-frequency bin count
    if (nneg > 0) {
        if (num <= Nx) {                 // down/same: put them right after nyq
            for (int i = 0; i < nneg; ++i) Y[nyq + i] = X[Nx - nneg + i];
        } else {                         // up: put them at the tail
            for (int i = 0; i < nneg; ++i) Y[num - nneg + i] = X[Nx - nneg + i];
        }
    }
    if (N % 2 == 0) {
        if (num < Nx) {                  // downsampling: double Nyquist
            Y[N / 2] *= 2.0;
        } else if (Nx < num) {           // upsampling: halve & mirror Nyquist
            Y[N / 2] *= 0.5;
            Y[num - N / 2] = Y[N / 2];
        }
    }
    double scale = (double)num / (double)Nx;
    for (auto& c : Y) c *= scale;
    fft(Y, true);
    std::vector<double> out(num);
    for (int i = 0; i < num; ++i) out[i] = Y[i].real();
    return out;
}

// ---------- periodogram ----------
void periodogram(const std::vector<double>& x, double fs,
                 std::vector<double>& f, std::vector<double>& pxx) {
    int n = (int)x.size();
    std::vector<double> xd = detrend_constant(x);
    std::vector<double> w = blackman(n);
    std::vector<std::complex<double>> X(n);
    double s2 = 0;
    for (int i = 0; i < n; ++i) { X[i] = std::complex<double>(xd[i] * w[i], 0); s2 += w[i] * w[i]; }
    fft(X, false);
    int nf = n / 2 + 1;
    f.resize(nf); pxx.resize(nf);
    for (int i = 0; i < nf; ++i) {
        f[i] = (double)i * fs / (double)n;
        double mag = std::norm(X[i]);
        if (i > 0 && i < n / 2) mag *= 2.0;
        pxx[i] = mag / (fs * s2);
    }
}

// ---------- savitzky-golay 1st derivative, win=5 (pyPPG) ----------
std::vector<double> savitzky_golay_1st(const std::vector<double>& x) {
    // coeffs [-2,-1,0,1,2] negated -> [2,1,0,-1,-2], norm 10 (pyPPG lfilter + pad)
    std::vector<double> coeffs = { 2.0, 1.0, 0.0, -1.0, -2.0 };
    double norm = 10.0;
    int n = (int)x.size();
    std::vector<double> y(n, 0.0);
    for (int i = 0; i < n; ++i) {
        double acc = 0.0;
        for (int k = 0; k < 5; ++k)
            if (i - k >= 0) acc += coeffs[k] * x[i - k];
        y[i] = acc;
    }
    int half = 2;
    std::vector<double> out;
    out.reserve(n + 2 * half);
    double padv = y[std::min(5, n - 1)];
    for (int i = 0; i < half; ++i) out.push_back(padv);
    for (int i = std::min(4, n - 1); i < n; ++i) out.push_back(y[i]);
    double endv = y[n - 1];
    for (int i = 0; i < half; ++i) out.push_back(endv);
    for (auto& v : out) v /= norm;
    return out;
}

// ---------- firls (FIR least-squares) via discrete LSQ over bands ----------
std::vector<double> firls(int numtaps, const std::vector<double>& bands,
                          const std::vector<double>& desired) {
    int L = (numtaps - 1) / 2;
    int n = L + 1;
    const int G = 4096;
    std::vector<double> fgrid, dgrid;
    int m = (int)bands.size() / 2;
    for (int i = 0; i < m; ++i) {
        double f1 = bands[2 * i], f2 = bands[2 * i + 1];
        double a1 = desired[2 * i], a2 = desired[2 * i + 1];
        int cnt = std::max(2, (int)std::floor((f2 - f1) * G));
        for (int g = 0; g < cnt; ++g) {
            double fr = f1 + (f2 - f1) * g / (double)cnt;
            if (g == cnt - 1) fr = f2;
            double t = (fr - f1) / (f2 - f1);
            fgrid.push_back(fr);
            dgrid.push_back(a1 + t * (a2 - a1));
        }
    }
    int ng = (int)fgrid.size();
    std::vector<std::vector<double>> A(n, std::vector<double>(n, 0.0));
    std::vector<double> bb(n, 0.0);
    for (int j = 0; j < n; ++j) {
        for (int k = 0; k < n; ++k) {
            double s = 0;
            for (int g = 0; g < ng; ++g)
                s += std::cos(2 * PI * j * fgrid[g]) * std::cos(2 * PI * k * fgrid[g]);
            A[j][k] = s;
        }
        double s = 0;
        for (int g = 0; g < ng; ++g)
            s += dgrid[g] * std::cos(2 * PI * j * fgrid[g]);
        bb[j] = s;
    }
    for (int col = 0; col < n; ++col) {
        int piv = col;
        for (int r = col + 1; r < n; ++r)
            if (std::fabs(A[r][col]) > std::fabs(A[piv][col])) piv = r;
        if (std::fabs(A[piv][col]) < 1e-30) continue;
        std::swap(A[col], A[piv]); std::swap(bb[col], bb[piv]);
        double d = A[col][col];
        for (int c = 0; c < n; ++c) A[col][c] /= d;
        bb[col] /= d;
        for (int r = 0; r < n; ++r) {
            if (r == col) continue;
            double fct = A[r][col];
            for (int c = 0; c < n; ++c) A[r][c] -= fct * A[col][c];
            bb[r] -= fct * bb[col];
        }
    }
    std::vector<double> h(numtaps, 0.0);
    for (int k = 0; k <= L; ++k) { h[L + k] = bb[k]; if (k > 0) h[L - k] = bb[k]; }
    return h;
}

// ============================================================
// find_peaks (scipy-like)
// ============================================================
static std::vector<int> local_maxima(const std::vector<double>& x) {
    // scipy _local_maxima_1d: internal points only; plateau -> midpoint (floor)
    int n = (int)x.size();
    std::vector<int> pk;
    int i = 1, i_max = n - 1;
    while (i < i_max) {
        if (x[i - 1] < x[i]) {
            int i_ahead = i + 1;
            while (i_ahead < i_max && x[i_ahead] == x[i]) ++i_ahead;
            if (x[i_ahead] < x[i]) {
                pk.push_back((i + (i_ahead - 1)) / 2);
                i = i_ahead;
            }
        }
        ++i;
    }
    return pk;
}

// scipy _select_by_peak_distance: greedy, priority = peak height (x[peak]),
// ties -> larger index first, rejects neighbours within ceil(distance) both sides
static std::vector<int> select_by_peak_distance(const std::vector<int>& peaks,
                                                const std::vector<double>& x,
                                                double distance) {
    int n = (int)peaks.size();
    int distance_i = (int)std::ceil(distance);
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
        return x[peaks[a]] < x[peaks[b]]; // ascending priority; reversed later
    });
    std::vector<char> keep(n, 1);
    for (int i = n - 1; i >= 0; --i) {
        int j = order[i];
        if (!keep[j]) continue;
        int k = j - 1;
        while (k >= 0 && peaks[j] - peaks[k] < distance_i) { keep[k] = 0; --k; }
        k = j + 1;
        while (k < n && peaks[k] - peaks[j] < distance_i) { keep[k] = 0; ++k; }
    }
    std::vector<int> out;
    for (int i = 0; i < n; ++i) if (keep[i]) out.push_back(peaks[i]);
    return out;
}

static double peak_prominence(const std::vector<double>& x, int peak) {
    int n = (int)x.size();
    int left = peak;
    while (left > 0) { left--; if (x[left] > x[peak]) break; }
    double lmin = DBL_MAX;
    for (int i = left; i <= peak; ++i) lmin = std::min(lmin, x[i]);
    int right = peak;
    while (right < n - 1) { right++; if (x[right] > x[peak]) break; }
    double rmin = DBL_MAX;
    for (int i = peak; i <= right; ++i) rmin = std::min(rmin, x[i]);
    return x[peak] - std::max(lmin, rmin);
}

PeakInfo find_peaks(const std::vector<double>& x, double distance, double prominence) {
    // scipy.signal.find_peaks: local maxima -> distance filter (by height) -> prominence filter
    PeakInfo out;
    std::vector<int> pk = local_maxima(x);
    if (pk.empty()) return out;
    if (distance > 0.0) {
        pk = select_by_peak_distance(pk, x, distance);
        if (pk.empty()) return out;
    }
    if (prominence > 0.0) {
        std::vector<int> pk2;
        for (int p : pk) if (peak_prominence(x, p) >= prominence) pk2.push_back(p);
        pk = pk2;
    }
    out.pos = pk;
    for (int p : pk) out.prom.push_back(peak_prominence(x, p));
    return out;
}

// ============================================================
// helpers
// ============================================================
static std::vector<double> sig_neg(const std::vector<double>& x) {
    std::vector<double> y(x.size());
    for (size_t i = 0; i < x.size(); ++i) y[i] = -x[i];
    return y;
}
static std::vector<int> grow_to(const std::vector<int>& src, int len) {
    std::vector<int> dst(len, -1);
    for (int i = 0; i < (int)src.size() && i < len; ++i) dst[i] = src[i];
    return dst;
}
// Python round(): round half to even
static int banker_round(double x) {
    double f = std::floor(x);
    double d = x - f;
    if (d > 0.5) return (int)f + 1;
    if (d < 0.5) return (int)f;
    return ((long long)f % 2 == 0) ? (int)f : (int)f + 1;
}

// ============================================================
// preprocessing (preproc.py)
// ============================================================
static PpgSignals preprocess_impl(const std::vector<double>& v, double fs, bool filtering,
                      double fL, double fH, int order, double stopbandDb, bool smoothing,
                      int sm_ppg, int sm_vpg, int sm_apg, int sm_jpg) {
    PpgSignals s;
    s.fs = fs;
    s.raw = v;
    int n = (int)v.size();
    s.raw_time.resize(n);
    for (int i = 0; i < n; ++i) s.raw_time[i] = (double)i / fs;

    if (filtering) {
        std::vector<double> b, a;
        cheby2_bandpass(order, stopbandDb, fL, fH, fs, b, a);
        std::vector<double> ppg_cb2 = filtfilt(b, a, v);
        s.ppg = std::move(ppg_cb2);
    } else {
        s.ppg = v;
    }

    if (smoothing) {
        const int win = std::max(1, (int)std::lround(fs * sm_ppg / 1000.0));
        std::vector<double> B(win, 1.0 / win);
        s.ppg = filtfilt(B, { 1.0 }, s.ppg);
    }

    if (fs >= 150.0) {
        // Derivatives are always smoothed with a moving average (even when the
        // caller disables band-pass filtering). Raw second/third derivatives are
        // dominated by noise, which makes the downstream APG/JPG fiducial points
        // (a,b,c,d,e,f,p1,p2) unreliable and causes their biomarker values to
        // diverge from the pyPPG reference. Keeping the smoothing here makes the
        // filtering=false path consistent with filtering=true.
        int win = (int)std::lround(fs * sm_vpg / 1000.0);
        std::vector<double> B1(win, 1.0 / win);
        std::vector<double> dx = gradient(s.ppg);
        s.vpg = filtfilt(B1, { 1.0 }, dx);
        win = (int)std::lround(fs * sm_apg / 1000.0);
        std::vector<double> B2(win, 1.0 / win);
        std::vector<double> ddx = gradient(s.vpg);
        s.apg = filtfilt(B2, { 1.0 }, ddx);
        win = (int)std::lround(fs * sm_jpg / 1000.0);
        std::vector<double> B3(win, 1.0 / win);
        std::vector<double> dddx = gradient(s.apg);
        s.jpg = filtfilt(B3, { 1.0 }, dddx);
    } else {
        s.vpg = gradient(s.ppg);
        s.apg = gradient(s.vpg);
        s.jpg = gradient(s.apg);
    }
    return s;
}

PpgSignals preprocess(const std::vector<double>& v, double fs, bool filtering,
                      double fL, double fH, int order,
                      int sm_ppg, int sm_vpg, int sm_apg, int sm_jpg) {
    return preprocess_impl(v, fs, filtering, fL, fH, order, 20,
        filtering && fs >= 75.0, sm_ppg, sm_vpg, sm_apg, sm_jpg);
}

PpgSignals preprocess_configured(const std::vector<double>& v, double fs,
    bool bandpass, double lowHz, double highHz, int order, double stopbandDb,
    bool smoothing, int windowMs) {
    return preprocess_impl(v, fs, bandpass, lowHz, highHz, order, stopbandDb,
        smoothing, windowMs, 10, 10, 10);
}

// ============================================================
// beat detection (get_peak_onset, PPGdet)
// ============================================================
static std::vector<double> def_bandpass(const std::vector<double>& sig, double fs,
                                        double lower_cutoff, double upper_cutoff) {
    std::vector<double> b = cheby2_analog_bandpass_num(5, 60,
                                                       2 * PI * lower_cutoff,
                                                       2 * PI * upper_cutoff);
    std::reverse(b.begin(), b.end()); // ascending -> descending (lfilter order)
    return filtfilt(b, { 1.0 }, sig);
}

static int estimate_hr(const std::vector<double>& sig, double fs, double fl_hz,
                       double fh_hz, double hr_past) {
    std::vector<double> f, pxx;
    periodogram(sig, fs, f, pxx);
    // replicate pyPPG estimate_HR two-stage filtering
    std::vector<double> rf, rp;
    for (size_t i = 0; i < f.size(); ++i)
        if (f[i] >= fl_hz && f[i] <= fh_hz) { rf.push_back(f[i]); rp.push_back(pxx[i]); }
    std::vector<double> rf2, rp2;
    if (hr_past / 60.0 < fl_hz || hr_past / 60.0 > fh_hz) {
        for (size_t i = 0; i < rf.size(); ++i)
            if (rf[i] > fl_hz) { rf2.push_back(rf[i]); rp2.push_back(rp[i]); }
    } else {
        for (size_t i = 0; i < rf.size(); ++i)
            if (rf[i] >= hr_past / 60.0 * 0.5 && rf[i] <= hr_past / 60.0 * 1.4) { rf2.push_back(rf[i]); rp2.push_back(rp[i]); }
    }
    if (rf2.empty()) return 0;
    int max_el = 0;
    for (size_t i = 1; i < rp2.size(); ++i)
        if (rp2[i] > rp2[max_el]) max_el = (int)i;
    return (int)(rf2[max_el] * 60.0);
}

std::vector<int> detect_maxima(const std::vector<double>& sig, double percentile_val,
                               double hr_win) {
    double tr = percentile(sig, percentile_val);
    if (hr_win == 0.0) {
        std::vector<int> m;
        for (int i = 1; i + 1 < (int)sig.size(); ++i)
            if (sig[i] > sig[i - 1] && sig[i] > sig[i + 1] && sig[i] > tr) m.push_back(i);
        return m;
    }
    PeakInfo mx = find_peaks(sig, hr_win, 0.0);
    PeakInfo mn = find_peaks(sig_neg(sig), hr_win, 0.0);
    std::vector<double> intensity;
    for (int i = 0; i < (int)mx.pos.size(); ++i) {
        int ml = mx.pos[i];
        double bestv = 1e300; int besti = 0;
        for (int j = 0; j < (int)mn.pos.size(); ++j) {
            double d = std::fabs((double)ml - mn.pos[j]);
            if (d < bestv) { bestv = d; besti = j; }
        }
        intensity.push_back(sig[ml] - sig[mn.pos[besti]]);
    }
    double tr2 = 0.0;
    if (!intensity.empty()) {
        double sum = 0; for (double v : intensity) sum += v;
        tr2 = (sum / (double)intensity.size()) * 0.25;
    }
    double mn_sig = *std::min_element(sig.begin(), sig.end());
    std::vector<double> shifted(sig.size());
    for (size_t i = 0; i < sig.size(); ++i) shifted[i] = sig[i] + mn_sig;
    PeakInfo res = find_peaks(shifted, hr_win, tr2);
    return res.pos;
}

static void find_onsets_cpp(const std::vector<double>& sig, double fs, double fl_hz,
                            double fh_hz, std::vector<int>& peaks, double med_hr,
                            std::vector<int>& onsets) {
    (void)fl_hz; (void)fh_hz;
    // 在实际输出波形上寻找相邻主峰间的谷底。旧实现对已滤波信号再次使用
    // 检测滤波器，并强制上升段 >120 ms，容易删除正常的快速上升脉搏。
    // 起点与主峰始终使用同一采样率、同一波形，避免滤波后相位/形态不一致。
    std::vector<int> accepted;
    onsets.clear();
    const int margin = std::max(1, static_cast<int>(fs * 0.02));
    std::vector<double> rises(peaks.size(), 0.0);
    for (size_t i = 0; i < peaks.size(); ++i) {
        const int hi = peaks[i] - margin;
        const int lo = i ? peaks[i-1] + margin : std::max(0, peaks[i] - static_cast<int>(med_hr * 0.9));
        if (lo >= 0 && hi > lo && peaks[i] < static_cast<int>(sig.size()))
            rises[i] = sig[peaks[i]] - *std::min_element(sig.begin() + lo, sig.begin() + hi + 1);
    }
    size_t candidate = 0;
    for (int peak : peaks) {
        const size_t index = candidate++;
        // 小幅重搏隆起也可能进入原始候选集。仅在附近存在明显更强的脉搏时
        // 排除不足其 30% 的候选，避免慢心率时将一次脉搏误拆成两次。
        double localRise = rises[index];
        for (size_t j = index; j > 0 && peak - peaks[j-1] < fs * 1.5; --j)
            localRise = std::max(localRise, rises[j-1]);
        for (size_t j = index+1; j < peaks.size() && peaks[j] - peak < fs * 1.5; ++j)
            localRise = std::max(localRise, rises[j]);
        if (rises[index] < localRise * 0.30) continue;
        if (peak < margin || peak >= static_cast<int>(sig.size())) continue;
        const int lo = accepted.empty()
            ? std::max(0, peak - static_cast<int>(med_hr * 0.9))
            : accepted.back() + margin;
        const int hi = peak - margin;
        if (hi <= lo) continue;
        const int onset = static_cast<int>(std::min_element(sig.begin() + lo,
            sig.begin() + hi + 1) - sig.begin());
        // 边界最小值没有谷底支撑，不能据此生成一个假周期。
        if (onset <= lo || onset >= hi || !(sig[peak] > sig[onset])) continue;
        onsets.push_back(onset);
        accepted.push_back(peak);
    }
    peaks.swap(accepted);
}

static std::vector<int> find_pulse_peaks(const std::vector<int>& p2, const std::vector<int>& p3) {
    std::vector<int> p4;
    for (int pk : p2) {
        for (int q : p3) {
            if (q > pk) { p4.push_back(q); break; }
        }
    }
    std::sort(p4.begin(), p4.end());
    p4.erase(std::unique(p4.begin(), p4.end()), p4.end());
    return p4;
}

BeatDetUp beat_det_settings() {
    BeatDetUp up;
    up.fl_hz = up.fl / 60.0;
    up.fh_hz = up.fh / 60.0;
    return up;
}

static void get_peak_onset(const std::vector<double>& ppg, double fso,
                           std::vector<int>& peaks, std::vector<int>& onsets,
                           double& median_hr_out) {
    BeatDetUp up = beat_det_settings();
    const double fs = 75.0;
    // Robustness fix: pyPPG assumes the input PPG is already band-pass filtered by
    // Preprocess. When the caller disables preprocess filtering (raw signal with a
    // large DC offset and broadband noise), two things break here:
    //   1) resampling to 75 Hz aliases high-frequency noise into the passband;
    //   2) def_bandpass() applies an *analog* cheby2 numerator (coefficients up to
    //      ~1e8) directly via filtfilt, which numerically blows up on a DC offset
    //      (output ~1e20) and corrupts HR estimation / collapses hr_win to ~3
    //      samples, causing a large number of missed beats.
    // Guard by applying a numerically-stable digital band-pass (same shape as the
    // Preprocess filter) only when the input still carries a significant DC offset
    // relative to its own dynamics. An already-filtered signal (mean ~ 0) is left
    // untouched, so the filtering=true path stays bit-identical to pyPPG.
    std::vector<double> ppg_prepared = ppg;
    {
        double dc = 0.0;
        for (double v : ppg) dc += v;
        dc /= (double)ppg.size();
        double spread = 0.0;
        for (double v : ppg) spread += (v - dc) * (v - dc);
        spread = std::sqrt(spread / (double)ppg.size());
        // If the DC offset dominates the signal dynamics (raw ADC data: ratio ~200)
        // the input is unfiltered raw data; a band-pass filtered signal has ratio < 3.
        // Use a conservative threshold so the filtering=true path is never re-filtered.
        if (spread > 0.0 && std::fabs(dc) > spread * 10.0) {
            std::vector<double> b, a;
            cheby2_bandpass(4, 20, 0.5000001, 12.0, fso, b, a);
            ppg_prepared = filtfilt(b, a, ppg);
            if (fso >= 75.0) {
                int win = (int)std::lround(fso * 50.0 / 1000.0);
                std::vector<double> B(win, 1.0 / win);
                ppg_prepared = filtfilt(B, { 1.0 }, ppg_prepared);
            }
        }
    }
    std::vector<double> x = resample(ppg_prepared, (int)std::lround((double)ppg_prepared.size() * (fs / fso)));
    double win_sec = 10.0;
    int w = (int)(fs * win_sec);
    int step = banker_round(0.8 * w);
    std::vector<int> win_starts;
    // 末窗必须实际处理，不能作为不参与计算的哨兵，否则尾部最多漏掉 8 秒。
    w = std::min(w, static_cast<int>(x.size()));
    if (w < static_cast<int>(fs * 2)) { peaks.clear(); onsets.clear(); return; }
    for (int start = 0; start + w <= static_cast<int>(x.size()); start += step)
        win_starts.push_back(start);
    const int tail = static_cast<int>(x.size()) - w;
    if (win_starts.empty() || win_starts.back() != tail) win_starts.push_back(tail);

    double hr_win = 0.0;
    std::vector<int> px = detect_maxima(x, 0.0, 0.0);
    if (px.empty()) { peaks.clear(); onsets.clear(); return; }

    std::vector<int> all_p4;
    std::vector<double> all_hr;
    double hr_past = 0.0, hrvi = 0.0;
    for (int win_no = 0; win_no < (int)win_starts.size(); ++win_no) {
        int start = win_starts[win_no];
        std::vector<double> curr_x(x.begin() + start, x.begin() + start + w);
        std::vector<double> y1 = def_bandpass(curr_x, fs, 0.9 * up.fl_hz, 3.0 * up.fh_hz);
        int hr = estimate_hr(y1, fs, up.fl_hz, up.fh_hz, hr_past);
        hr_past = hr;
        all_hr.push_back(hr);
        if (hr > 40) {
            if (win_no == 0) {
                std::vector<int> p1 = detect_maxima(y1, 0.0, hr_win);
                if (p1.size() >= 2) {
                    std::vector<double> diffs;
                    for (size_t i = 1; i < p1.size(); ++i) diffs.push_back((double)(p1[i] - p1[i - 1]));
                    double tr = percentile(diffs, 50.0);
                    std::vector<double> d2;
                    for (double d : diffs) if (d >= tr) d2.push_back(d);
                    if (!d2.empty()) {
                        double m = mean(d2);
                        double sd = stddev_pop(d2);
                        hrvi = sd / m * 5.0;
                    }
                }
            }
            hr_win = fs / ((1.0 + hrvi) * 3.0);
        } else {
            hr_win = 0.0;
        }
        std::vector<double> y2 = def_bandpass(curr_x, fs, 0.9 * up.fl_hz, 2.5 * hr / 60.0);
        std::vector<double> y2_deriv = savitzky_golay_1st(y2);
        std::vector<int> p2 = detect_maxima(y2_deriv, up.deriv_threshold, hr_win);
        std::vector<double> y3 = def_bandpass(curr_x, fs, 0.9 * up.fl_hz, 10.0 * hr / 60.0);
        std::vector<int> p3 = detect_maxima(y3, 50.0, hr_win);
        std::vector<int> p4 = find_pulse_peaks(p2, p3);
        if (p4.size() > (size_t)banker_round(win_sec / 2.0)) {
            std::vector<double> diffs;
            for (size_t i = 1; i < p4.size(); ++i) diffs.push_back((double)(p4[i] - p4[i - 1]));
            double tr = percentile(diffs, 30.0);
            std::vector<double> d2;
            for (double d : diffs) if (d >= tr) d2.push_back(d);
            std::vector<double> pos;
            for (double v : all_hr) if (v > 0) pos.push_back(v);
            double med_hr = pos.empty() ? 0.0 : median(pos);
            if (!d2.empty()) {
                double m = mean(d2);
                if (med_hr * 0.5 < m && med_hr * 1.5 < m) {
                    double sd = stddev_pop(d2);
                    hrvi = sd / m * 10.0;
                }
            }
        }
        for (int p : p4) all_p4.push_back(start + p);
    }
    std::sort(all_p4.begin(), all_p4.end());
    all_p4.erase(std::unique(all_p4.begin(), all_p4.end()), all_p4.end());

    // full median of all_hr (used for find_onsets distance); filtered median for HRVI
    std::vector<double> poshr;
    for (double v : all_hr) if (v > 0) poshr.push_back(v);
    double med_full = all_hr.empty() ? 0.0 : median(all_hr);
    median_hr_out = poshr.empty() ? 0.0 : median(poshr);

    peaks.clear();
    for (int p : all_p4) peaks.push_back((int)((double)p / fs * fso));

    // 重叠检测窗会产生同一主峰的相邻候选。先在原波形上对齐极大值，再按
    // 不应期合并，不能让重复候选进入起点搜索而挤掉下一搏。
    std::vector<int> aligned;
    const int radius = std::max(1, static_cast<int>(fso * 0.08));
    for (int p : peaks) {
        int lo = std::max(0, p - radius), hi = std::min(static_cast<int>(ppg_prepared.size()), p + radius + 1);
        if (lo < hi) aligned.push_back(static_cast<int>(std::max_element(
            ppg_prepared.begin() + lo, ppg_prepared.begin() + hi) - ppg_prepared.begin()));
    }
    std::sort(aligned.begin(), aligned.end());
    peaks.clear();
    const int refractory = std::max(1, static_cast<int>(fso * 0.24));
    for (int p : aligned) {
        if (peaks.empty() || p - peaks.back() >= refractory) peaks.push_back(p);
        else if (ppg_prepared[p] > ppg_prepared[peaks.back()]) peaks.back() = p;
    }

    // Recover a clear systolic maximum skipped by derivative peak detection.
    // Restrict this to gaps much longer than the median beat, with a deep
    // trough on either side of the candidate; a dicrotic shoulder cannot pass.
    if (peaks.size() >= 4) {
        std::vector<double> intervals;
        for (size_t i = 1; i < peaks.size(); ++i)
            intervals.push_back(static_cast<double>(peaks[i] - peaks[i-1]));
        const double typical = median(intervals);
        std::vector<int> recovered;
        for (size_t i = 1; i < peaks.size(); ++i) {
            const int left = peaks[i-1], right = peaks[i];
            recovered.push_back(left);
            if (right - left <= typical * 1.6) continue;
            const int lo = left + static_cast<int>(typical * 0.45);
            const int hi = right - static_cast<int>(typical * 0.45);
            int best = -1;
            double bestRise = 0.0;
            for (int j = lo; j < hi && j + 1 < static_cast<int>(ppg_prepared.size()); ++j) {
                if (j < 1 || ppg_prepared[j] < ppg_prepared[j-1] ||
                    ppg_prepared[j] <= ppg_prepared[j+1]) continue;
                const double leftMin = *std::min_element(ppg_prepared.begin() + left,
                                                         ppg_prepared.begin() + j);
                const double rightMin = *std::min_element(ppg_prepared.begin() + j + 1,
                                                          ppg_prepared.begin() + right);
                const double rise = std::min(ppg_prepared[j] - leftMin,
                                             ppg_prepared[j] - rightMin);
                if (rise > bestRise) { bestRise = rise; best = j; }
            }
            if (best >= 0) {
                const double leftValley = *std::min_element(ppg_prepared.begin() + left,
                                                            ppg_prepared.begin() + best);
                const double rightValley = *std::min_element(ppg_prepared.begin() + best + 1,
                                                             ppg_prepared.begin() + right);
                const double neighborRise = std::min(ppg_prepared[left] - leftValley,
                                                     ppg_prepared[right] - rightValley);
                if (bestRise > neighborRise * 0.4) recovered.push_back(best);
            }
        }
        recovered.push_back(peaks.back());
        peaks.swap(recovered);
    }

    onsets.clear();
    if (!peaks.empty() && med_full > 0) {
        // find_onsets_cpp 处理的是原采样率信号，距离不能继续使用 75 Hz 的点数。
        double med_dist = 60.0 / med_full * fso;
        // pyPPG runs find_onsets and peak correction on the (filtered) self.ppg;
        // use the same prepared signal so the filtering=false path matches.
        const std::vector<double>& sig_ref = ppg_prepared;
        find_onsets_cpp(sig_ref, fso, up.fl_hz, up.fh_hz, peaks, med_dist, onsets);
        for (size_t i = 0; i + 1 < onsets.size(); ++i) {
            int ml = onsets[i], mr = onsets[i + 1];
            int besti = ml; double bestv = -1e300;
            for (int j = ml; j < mr; ++j)
                if (sig_ref[j] > bestv) { bestv = sig_ref[j]; besti = j; }
            if (i < peaks.size() && peaks[i] != besti) peaks[i] = besti;
        }
        find_onsets_cpp(sig_ref, fso, up.fl_hz, up.fh_hz, peaks, med_dist, onsets);
        for (size_t i = 0; i + 1 < onsets.size(); ) {
            if (onsets[i + 1] == onsets[i]) {
                onsets.erase(onsets.begin() + i);
                if (i < peaks.size()) peaks.erase(peaks.begin() + i);
            } else ++i;
        }
        for (size_t i = 0; i < peaks.size(); ) {
            if (i < onsets.size() && (peaks[i] - onsets[i]) < fso / 30.0) {
                peaks.erase(peaks.begin() + i);
                onsets.erase(onsets.begin() + i);
            } else ++i;
        }
    }
}

// ============================================================
// fiducial points
// ============================================================
static void get_dicrotic_notch(const std::vector<double>& ppg, double fs,
                               const std::vector<int>& peaks, const std::vector<int>& onsets,
                               std::vector<int>& dn) {
    int n = (int)ppg.size();
    std::vector<double> dxx;
    for (int i = 0; i + 2 < n; ++i) dxx.push_back(ppg[i] - 2 * ppg[i + 1] + ppg[i + 2]);
    double Fn = fs / 2.0;
    std::vector<double> bands = { 0.0, 20.0 / Fn, 25.0 / Fn, 1.0 };
    std::vector<double> desired = { 1.0, 1.0, 0.0, 0.0 };
    std::vector<double> b = firls(21, bands, desired);
    std::vector<double> lp_ppg = filtfilt(b, { 1.0 }, dxx);
    dn.clear();
    for (int i = 0; i < (int)onsets.size() - 1; ++i) {
        int oi = onsets[i], oj = onsets[i + 1];
        std::vector<double> nth_beat(lp_ppg.begin() + oi, lp_ppg.begin() + oj);
        int nb = (int)nth_beat.size();
        int i_Pmax = peaks[i] - oi;
        double t_Pmax = (double)(peaks[i] - oi) / fs;
        double T_beat = (double)(nb - 1) / fs;
        double t_w;
        if (peaks.size() > 1) {
            if (i < 3) {
                double m = 0; for (size_t k = 1; k < peaks.size(); ++k) m += (peaks[k] - peaks[k - 1]);
                m /= (double)(peaks.size() - 1);
                t_w = -0.1 * (m / fs) + 0.45;
            } else {
                double m = 0;
                for (int k = i - 3; k < i; ++k) m += (peaks[k] - onsets[k]);
                m /= 3.0;
                t_w = m / fs;
            }
        } else t_w = std::nan("");
        double tau_wmax;
        if (t_w != T_beat) tau_wmax = (t_w - t_Pmax) / (T_beat - t_Pmax);
        else tau_wmax = 0.9;
        double beta = 5.0;
        double alfa = (beta * tau_wmax - 2 * tau_wmax + 1) / (1 - tau_wmax);
        if (alfa > 4.5 || alfa < 1.5) {
            double m = 0; for (size_t k = 1; k < peaks.size(); ++k) m += (peaks[k] - peaks[k - 1]);
            m /= (double)(peaks.size() - 1);
            t_w = -0.1 * (m / fs) + 0.45;
            tau_wmax = (t_w - t_Pmax) / (T_beat - t_Pmax);
            alfa = (beta * tau_wmax - 2 * tau_wmax + 1) / (1 - tau_wmax);
        }
        std::vector<double> tau(nb, 0.0);
        for (int k = 0; k < nb; ++k) {
            double t = (double)k / fs;
            if (T_beat - t_Pmax != 0) tau[k] = (t - t_Pmax) / (T_beat - t_Pmax);
        }
        for (int k = 0; k < i_Pmax && k < nb; ++k) tau[k] = 0.0;
        double maxv = -1e300; int maxi = 0;
        for (int k = 0; k < nb; ++k) {
            double w;
            if (alfa > 1) w = std::pow(tau[k], alfa - 1.0) * std::pow(1.0 - tau[k], beta - 1.0);
            else           w = tau[k] * std::pow(1.0 - tau[k], beta - 1.0);
            double pp = w * nth_beat[k];
            if (!std::isnan(pp) && pp > maxv) { maxv = pp; maxi = k; }
        }
        int shift = (int)(fs * 0.026);
        dn.push_back(maxi + oi + shift);
    }
}

static void get_diastolic_peak(const std::vector<double>& ppg, const std::vector<double>& vpg,
                               const std::vector<int>& onsets, const std::vector<int>& dn,
                               const std::vector<int>& e, std::vector<int>& dp) {
    dp.assign(dn.size(), -1);
    for (int i = 0; i < (int)dn.size(); ++i) {
        if (i + 1 >= (int)onsets.size()) { dp[i] = -1; continue; }
        double len_segments = (double)(onsets[i + 1] - onsets[i]) * 0.80;
        int end_segment = (int)(onsets[i] + len_segments);
        int start_segment = -1;
        PeakInfo pk;
        // attempt 1: ppg from dn[i]
        if (dn[i] >= 0 && dn[i] < end_segment) {
            start_segment = dn[i];
            std::vector<double> seg(ppg.begin() + start_segment, ppg.begin() + end_segment);
            pk = find_peaks(seg, 0, 0.0);
        }
        // fallback: vpg from e[i]
        if (pk.pos.empty() && e[i] >= 0 && e[i] < end_segment) {
            start_segment = e[i];
            std::vector<double> seg2(vpg.begin() + start_segment, vpg.begin() + end_segment);
            pk = find_peaks(seg2, 0, 0.0);
        }
        if (pk.pos.empty()) { dp[i] = -1; continue; }
        dp[i] = pk.pos[0] + start_segment;
    }
}

// 最终形态校验：导数上的局部极大值不等于 PPG 上存在一个重搏峰。
// 保留下降支曲率法得到的切迹估计，但只有 PPG 确实再次上升并形成峰谷时
// 才输出重搏峰；否则用现有接口约定 -1 表示缺失，不能把下一搏当成本搏。
static void validate_pulse_morphology(const PpgSignals& s, Fiducials& f) {
    const auto& y = s.ppg;
    const size_t count = f.off.size();
    f.dpSource.assign(count, 0);
    f.dpConfidence.assign(count, 0.0f);
    std::vector<bool> qualityOk(count, false);
    std::vector<double> cleanOffsets;
    std::vector<double> beatOffset(count, std::nan(""));
    for (size_t i = 0; i < f.off.size(); ++i) {
        const int on = f.on[i], sp = f.sp[i], off = f.off[i];
        const int period = off - on;
        const int gap = std::max(1, static_cast<int>(s.fs * 0.02));
        const int lo = sp + std::max(gap, static_cast<int>(period * 0.25));
        const int hi = std::min(off - gap, sp + static_cast<int>(period * 0.55));
        f.dp[i] = -1;
        if (on < 0 || sp <= on || off <= sp || off >= static_cast<int>(y.size()) || lo >= hi) {
            f.dn[i] = -1; continue;
        }
        const double amplitude = y[sp] - y[on];
        if (!(amplitude > 0)) { f.dn[i] = -1; continue; }
        // Beat SQI: reject motion/noise whose five-sample high-frequency residual
        // is large relative to the systolic pulse. The prepared PPG is used here.
        double noise2 = 0.0;
        for (int j = on + 1; j < off - 1; ++j) {
            const double residual = y[j] - (y[j-1] + y[j+1]) * 0.5;
            noise2 += residual * residual;
        }
        const double noise = std::sqrt(noise2 / std::max(1, period - 2));
        if (noise > amplitude * 0.06) { f.dn[i] = -1; continue; }
        qualityOk[i] = true;
        // 真实峰谷优先：要求重搏上升幅度至少为本搏幅值的 1%，抑制微小抖动。
        int trough = -1, bestNotch = -1, bestPeak = -1;
        // A smooth reflected peak may rise less than 1% of the systolic pulse.
        // Compare the local rise to measured beat noise instead.
        double bestRise = std::max(amplitude * 0.0008, noise * 3.0);
        for (int j = sp + gap; j < hi; ++j) {
            if (y[j] <= y[j - 1] && y[j] < y[j + 1]) trough = j;
            if (j >= lo && trough >= 0 && j - trough >= gap && y[j] >= y[j - 1] && y[j] > y[j + 1]) {
                const double rise = y[j] - y[trough];
                if (rise > bestRise && y[j] > y[on] && y[j] < y[sp]) {
                    bestRise = rise; bestNotch = trough; bestPeak = j;
                }
            }
        }
        if (bestPeak >= 0) {
            f.dn[i] = bestNotch; f.dp[i] = bestPeak;
            f.dpSource[i] = 1;
            f.dpConfidence[i] = static_cast<float>(std::min(1.0, 0.75 + bestRise / amplitude));
            if (i < f.f.size() && f.f[i] > bestPeak &&
                f.f[i] - bestPeak < period * 0.15 &&
                bestRise >= std::max(amplitude * 0.0008, noise * 5.0))
            {
                beatOffset[i] = static_cast<double>(f.f[i] - bestPeak) / period;
                cleanOffsets.push_back(beatOffset[i]);
            }
        }
        // 单调下降的肩部可能没有 PPG 局部谷底；允许保留曲率切迹估计，
        // 但必须位于本搏下降支、远离末端谷底，且曲率为正。
        const int dn = f.dn[i];
        if (dn < lo || dn >= hi || dn >= static_cast<int>(s.apg.size()) || !(s.apg[dn] > 0))
            f.dn[i] = -1;
    }
    // Learn f-dp only from clear PPG peaks. A median across clean beats removes
    // the systematic APG phase offset without allowing weak beats to train it.
    std::vector<double> acceptedPhase;
    std::vector<double> acceptedNotchPhase;
    for (size_t i = 0; i < count; ++i) {
        const int on = f.on[i], sp = f.sp[i], off = f.off[i], period = off - on;
        if (on < 0 || sp <= on || off >= static_cast<int>(y.size()) || period <= 0 ||
            !qualityOk[i]) continue;
        auto plausible = [&](int p) {
            return p > sp && p < off && p >= sp + static_cast<int>(period * 0.25) &&
                   p <= sp + static_cast<int>(period * 0.55) &&
                   y[p] > y[on] && y[p] < y[sp];
        };
        int candidate = f.dp[i];
        if (candidate < 0 && i < f.w.size() && i < f.f.size()) {
            const int w = f.w[i], apgF = f.f[i];
            if (w > sp && apgF > w && apgF < off) {
                // A positive-to-negative VPG crossing is a PPG maximum.
                for (int j = std::max(w, sp + static_cast<int>(period * 0.25));
                     j < std::min(apgF, sp + static_cast<int>(period * 0.55)) &&
                     j + 1 < static_cast<int>(s.vpg.size()); ++j) {
                    if (s.vpg[j] >= 0 && s.vpg[j+1] < 0 && plausible(j)) {
                        candidate = j; f.dpSource[i] = 2; f.dpConfidence[i] = 0.65f; break;
                    }
                }
            }
        }
        if (candidate < 0 && cleanOffsets.size() >= 10 && i < f.f.size() && i < f.w.size() &&
            i < f.e.size() && f.e[i] > sp && f.w[i] > f.e[i] && f.f[i] > f.w[i]) {
            // Use ten nearest clean beats, rather than a session-wide offset,
            // so slow changes in wave shape do not bias the fallback.
            std::vector<std::pair<size_t, double>> nearby;
            for (size_t k = 0; k < beatOffset.size(); ++k)
                if (std::isfinite(beatOffset[k]))
                    nearby.emplace_back(k > i ? k - i : i - k, beatOffset[k]);
            std::sort(nearby.begin(), nearby.end(), [](const auto& a, const auto& b) {
                return a.first < b.first;
            });
            std::vector<double> localOffsets;
            for (size_t k = 0; k < std::min<size_t>(10, nearby.size()); ++k)
                localOffsets.push_back(nearby[k].second);
            const int p = static_cast<int>(std::lround(f.f[i] - median(localOffsets) * period));
            if (plausible(p)) { candidate = p; f.dpSource[i] = 3; f.dpConfidence[i] = 0.40f; }
        }
        if (candidate >= 0 && plausible(candidate)) {
            const double phase = static_cast<double>(candidate - sp) / period;
            if (acceptedPhase.size() >= 5) {
                const size_t start = acceptedPhase.size() > 6 ? acceptedPhase.size() - 6 : 0;
                const std::vector<double> recent(acceptedPhase.begin() + start, acceptedPhase.end());
                const double center = median(recent);
                std::vector<double> deviations;
                for (double v : recent) deviations.push_back(std::abs(v - center));
                if (std::abs(phase - center) > std::max(0.09, 3.0 * median(deviations))) candidate = -1;
            }
            if (candidate >= 0) {
                // Keep a notch before the selected peak; on weak morphology use
                // the lowest PPG sample between systole and the selected peak.
                if (f.dn[i] <= sp || f.dn[i] >= candidate) {
                    const int trough = static_cast<int>(std::min_element(y.begin() + sp + 1,
                                                                          y.begin() + candidate) - y.begin());
                    f.dn[i] = trough < candidate - 1 &&
                        y[candidate] - y[trough] > std::max((y[sp] - y[on]) * 0.0008, 3.0 *
                        std::abs(y[trough] - 0.5 * (y[trough-1] + y[trough+1]))) ? trough : -1;
                }
                acceptedPhase.push_back(phase);
                if (f.dn[i] > sp && f.dn[i] < candidate) {
                    const double notchPhase = static_cast<double>(f.dn[i] - sp) / period;
                    if (acceptedNotchPhase.size() >= 5) {
                        const size_t start = acceptedNotchPhase.size() > 6 ? acceptedNotchPhase.size() - 6 : 0;
                        const std::vector<double> recent(acceptedNotchPhase.begin() + start, acceptedNotchPhase.end());
                        if (std::abs(notchPhase - median(recent)) > 0.09) f.dn[i] = -1;
                    }
                    if (f.dn[i] >= 0) acceptedNotchPhase.push_back(notchPhase);
                }
                f.dp[i] = candidate;
                continue;
            }
        }
        f.dp[i] = -1; f.dpSource[i] = 0; f.dpConfidence[i] = 0.0f;
    }
}

static void get_vpg_fiducials(const std::vector<double>& vpg, const std::vector<int>& onsets,
                              std::vector<int>& u, std::vector<int>& v, std::vector<int>& w) {
    int m = (int)onsets.size() - 1;
    u.assign(m, -1); v.assign(m, -1); w.assign(m, -1);
    for (int i = 0; i < m; ++i) {
        int oi = onsets[i], oj = onsets[i + 1];
        if (oj <= oi) continue;
        int maxi = oi; double maxv = -1e300;
        for (int k = oi; k < oj; ++k) if (vpg[k] > maxv) { maxv = vpg[k]; maxi = k; }
        u[i] = maxi;
        int v_upper = (int)((double)(oj - oi) * 0.66 + oi);
        if (u[i] < 0 || u[i] >= v_upper) continue;
        int mini = u[i]; double minv = 1e300;
        for (int k = (int)u[i]; k < v_upper; ++k) if (vpg[k] < minv) { minv = vpg[k]; mini = k; }
        v[i] = mini - 1;
        if (v[i] < 0 || v[i] >= oj) continue;
        std::vector<double> seg(vpg.begin() + v[i], vpg.begin() + oj);
        PeakInfo pk = find_peaks(seg, 0, 0.0);
        if (!pk.pos.empty()) w[i] = pk.pos[0] + v[i] - 1;
    }
}

static void get_apg_fiducials(const std::vector<double>& ppg, const std::vector<double>& apg,
                              const std::vector<double>& jpg, const std::vector<int>& onsets,
                              const std::vector<int>& peaks, double fs,
                              std::vector<int>& a, std::vector<int>& b, std::vector<int>& c,
                              std::vector<int>& d, std::vector<int>& e, std::vector<int>& f) {
    int m = std::max(0, (int)onsets.size() - 1);
    a.assign(m, -1); b.assign(m, -1); c.assign(m, -1); d.assign(m, -1); e.assign(m, -1); f.assign(m, -1);
    // Zero-phase 8 Hz windowed-sinc lowpass for the noise-sensitive APG f point.
    // Other APG landmarks keep their existing preprocessing and timing.
    std::vector<double> apgForF = apg;
    if (fs > 20 && apg.size() > 80) {
        const int taps = std::min(81, std::max(21, static_cast<int>(std::lround(fs * 0.16)) | 1));
        std::vector<double> kernel(taps);
        double sum = 0;
        for (int k = 0; k < taps; ++k) {
            const int centered = k - taps / 2;
            const double sinc = centered == 0 ? 16.0 / fs :
                std::sin(2.0 * PI * 8.0 * centered / fs) / (PI * centered);
            kernel[k] = sinc * (0.54 - 0.46 * std::cos(2.0 * PI * k / (taps - 1)));
            sum += kernel[k];
        }
        for (double& v : kernel) v /= sum;
        apgForF = filtfilt(kernel, {1.0}, apg);
    }
    for (int i = 0; i < m; ++i) {
        int oi = onsets[i], oj = onsets[i + 1];
        if (oi < 0 || oj <= oi || (size_t)oj > ppg.size() ||
            (size_t)oj > apg.size() || (size_t)oj > jpg.size() ||
            (size_t)i >= peaks.size()) continue;
        // a
        int temp_pk = oi; double maxv = -1e300;
        for (int k = oi; k < oj; ++k) if (ppg[k] > maxv) { maxv = ppg[k]; temp_pk = k; }
        temp_pk = temp_pk - 1;
        if (temp_pk <= oi) continue;
        std::vector<double> seg(apg.begin() + oi, apg.begin() + temp_pk);
        PeakInfo pk = find_peaks(seg, 0, 0.0);
        int max_loc;
        if (!pk.pos.empty()) {
            int bi = 0; double bv = -1e300;
            for (size_t jj = 0; jj < pk.pos.size(); ++jj) if (seg[pk.pos[jj]] > bv) { bv = seg[pk.pos[jj]]; bi = (int)jj; }
            max_loc = pk.pos[bi];
        } else {
            max_loc = (int)(std::max_element(seg.begin(), seg.end()) - seg.begin());
        }
        a[i] = max_loc + oi - 1;
        if (a[i] < 0 || a[i] >= oj) continue;
        // b
        std::vector<double> seg2(apg.begin() + a[i], apg.begin() + oj);
        PeakInfo mk = find_peaks(sig_neg(seg2), 0, 0.0);
        if (mk.pos.empty()) continue;
        b[i] = mk.pos[0] + a[i] - 1;
        // e
        int e_lower = peaks[i];
        int e_upper = (int)((double)(oj - oi) * 0.6 + oi);
        if (e_lower < oi || e_lower >= oj) continue;
        std::vector<double> seg3;
        PeakInfo ek;
        // try apg[e_lower:e_upper]; if empty or no peaks, fallback apg[e_lower:oj]
        // Python returns an empty slice for reversed bounds; C++ does not.
        std::vector<double> seg3_try;
        if (e_lower < e_upper)
            seg3_try.assign(apg.begin() + e_lower, apg.begin() + e_upper);
        ek = find_peaks(seg3_try, 0, 0.0);
        if (seg3_try.empty() || ek.pos.empty()) {
            seg3.assign(apg.begin() + e_lower, apg.begin() + oj);
            ek = find_peaks(seg3, 0, 0.0);
        } else seg3 = seg3_try;
        if (e_lower < oj && !seg3.empty()) {
            if (!ek.pos.empty()) {
                int bi = 0; double bv = -1e300;
                for (size_t jj = 0; jj < ek.pos.size(); ++jj) if (seg3[ek.pos[jj]] > bv) { bv = seg3[ek.pos[jj]]; bi = (int)jj; }
                e[i] = ek.pos[bi] + e_lower - 1;
            } else {
                e[i] = (int)(std::max_element(seg3.begin(), seg3.end()) - seg3.begin()) + e_lower - 1;
            }
        } else e[i] = -1;
        // Independently detected landmarks can be out of order on noisy beats.
        // Keep dependent landmarks missing instead of constructing a reversed range.
        if (e[i] < oi || e[i] >= oj || b[i] < oi || b[i] >= e[i]) {
            e[i] = -1;
            continue;
        }
        // c
        std::vector<double> seg4(apg.begin() + b[i], apg.begin() + e[i]);
        PeakInfo ck = find_peaks(seg4, 0, 0.0);
        int max_loc2;
        if (!ck.pos.empty()) max_loc2 = ck.pos[0];
        else {
            std::vector<double> seg5(jpg.begin() + b[i], jpg.begin() + e[i]);
            PeakInfo ck2 = find_peaks(sig_neg(seg5), 0, 0.0);
            if (!ck2.pos.empty()) {
                int bi = 0; double bv = 1e300;
                for (size_t jj = 0; jj < ck2.pos.size(); ++jj) if (seg5[ck2.pos[jj]] < bv) { bv = seg5[ck2.pos[jj]]; bi = (int)jj; }
                max_loc2 = ck2.pos[bi];
            } else {
                PeakInfo ck3 = find_peaks(seg5, 0, 0.0);
                if (!ck3.pos.empty()) max_loc2 = ck3.pos[0];
                else max_loc2 = (int)(std::max_element(seg5.begin(), seg5.end()) - seg5.begin());
            }
        }
        c[i] = max_loc2 + b[i] - 1;
        if (c[i] < b[i] || c[i] >= e[i]) {
            c[i] = -1;
            continue;
        }
        // d
        std::vector<double> seg6(apg.begin() + c[i], apg.begin() + e[i]);
        PeakInfo dk = find_peaks(sig_neg(seg6), 0, 0.0);
        if (!dk.pos.empty()) {
            int bi = 0; double bv = 1e300;
            for (size_t jj = 0; jj < dk.pos.size(); ++jj) if (seg6[dk.pos[jj]] < bv) { bv = seg6[dk.pos[jj]]; bi = (int)jj; }
            d[i] = dk.pos[bi] + c[i] - 1;
        } else d[i] = c[i];
        // f
        std::vector<double> seg7(apgForF.begin() + e[i], apgForF.begin() + oj);
        PeakInfo fk = find_peaks(sig_neg(seg7), 0, 0.0);
        int min_loc;
        if (!fk.pos.empty() && fk.pos[0] < static_cast<int>((oj - oi) * 0.8))
            min_loc = fk.pos[0];
        else { f[i] = -1; continue; }
        f[i] = min_loc + e[i] - 1;
    }
}

static void get_jpg_fiducials(const std::vector<double>& jpg, const std::vector<int>& onsets,
                              const std::vector<int>& b, const std::vector<int>& c,
                              const std::vector<int>& d,
                              std::vector<int>& p1, std::vector<int>& p2) {
    int m = (int)onsets.size() - 1;
    p1.assign(m, -1); p2.assign(m, -1);
    for (int i = 0; i < m; ++i) {
        int oi = onsets[i], oj = onsets[i + 1];
        int ref_b;
        std::vector<int> cand;
        for (size_t jj = 0; jj < b.size(); ++jj) if (b[jj] > oi && b[jj] < oj) cand.push_back(b[jj]);
        if (cand.size() > 1) continue;  // python: int(array) raises -> whole pulse NaN
        ref_b = (cand.size() == 1) ? cand[0] : oi;
        if (ref_b >= oj) continue;
        std::vector<double> seg(jpg.begin() + ref_b, jpg.begin() + oj);
        PeakInfo pk = find_peaks(seg, 0, 0.0);
        int max_loc = pk.pos.empty() ? (int)(std::max_element(seg.begin(), seg.end()) - seg.begin()) : pk.pos[0];
        p1[i] = max_loc + ref_b - 1;
        // p2
        std::vector<int> candc, candd;
        for (size_t jj = 0; jj < c.size(); ++jj) if (c[jj] > oi && c[jj] < oj) candc.push_back(c[jj]);
        for (size_t jj = 0; jj < d.size(); ++jj) if (d[jj] > oi && d[jj] < oj) candd.push_back(d[jj]);
        if (candc.size() != 1 || candd.size() != 1) continue;
        int ref_start = p1[i], ref_end = oj, min_ind = 0;
        if (candd[0] > candc[0]) { ref_end = candd[0]; min_ind = -1; }
        else { ref_start = candc[0]; ref_end = oj; min_ind = 0; }
        if (ref_start >= ref_end) continue;
        std::vector<double> seg2(jpg.begin() + ref_start, jpg.begin() + ref_end);
        PeakInfo mk = find_peaks(sig_neg(seg2), 0, 0.0);
        if (!mk.pos.empty()) {
            int idx = (min_ind < 0) ? (int)mk.pos.size() - 1 : min_ind;
            p2[i] = mk.pos[idx] + ref_start - 1;
        } else p2[i] = ref_end;
    }
}

// Note: pyPPG's onset-correction (correction.on) always raises in Python because
// win_onr = fs*0.005 is a float used as a slice index -> TypeError -> skipped.
// We therefore do NOT apply any onset correction (matches observed behaviour).
static void correct_fiducials(const std::vector<double>& ppg, const std::vector<double>& vpg,
                              const std::vector<double>& apg, const std::vector<double>& jpg,
                              double fs, bool corr_dn, bool corr_dp,
                              bool corr_v, bool corr_w, bool corr_f,
                              Fiducials& f) {
    int n = (int)f.dn.size(); // per-pulse rows (on/sp carry one extra entry: 71 vs 70)
    auto clamp_seg = [&](int lo, int hi, size_t sz) -> std::pair<int,int> {
        if (lo < 0) lo = 0;
        if (hi > (int)sz) hi = (int)sz;
        return { lo, hi };
    };
    for (int i = 0; i < n; ++i) {
        // ---- correct dicrotic notch ----
        if (corr_dn && f.sp[i] >= 0 && f.dp[i] >= 0) {
            auto segr = clamp_seg(f.sp[i], f.dp[i], ppg.size());
            if (segr.second > segr.first) {
                std::vector<double> seg(ppg.begin() + segr.first, ppg.begin() + segr.second);
                PeakInfo mk = find_peaks(sig_neg(seg), 0, 0.0);
                // python: if more than one notch candidate -> `if diff_dn > ...` raises -> skip
                if (mk.pos.size() == 1) {
                    std::vector<int> min_dn = mk.pos; // relative positions
                    int abs_min_dn = min_dn[0] + f.sp[i];
                    int diff_dn = std::abs(abs_min_dn - f.dp[i]);
                    if (diff_dn > banker_round(fs / 100.0)) {
                        f.dn[i] = abs_min_dn;
                        bool done = false;
                        // try: dn = last min in ppg[sp:f] + sp
                        if (f.f[i] >= 0 && f.f[i] > f.sp[i]) {
                            auto segr2 = clamp_seg(f.sp[i], f.f[i], ppg.size());
                            if (segr2.second > segr2.first) {
                                std::vector<double> seg2(ppg.begin() + segr2.first, ppg.begin() + segr2.second);
                                PeakInfo mk2 = find_peaks(sig_neg(seg2), 0, 0.0);
                                if (!mk2.pos.empty()) {
                                    int v2 = mk2.pos.back() + f.sp[i];
                                    f.dn[i] = v2;
                                    if (f.dn[i] > abs_min_dn) f.dn[i] = abs_min_dn;
                                    done = true;
                                }
                            }
                        }
                        // except branch: dn = argmin(jpg[e:f]) + e
                        if (!done && f.e[i] >= 0 && f.f[i] >= 0 && f.f[i] > f.e[i]) {
                            auto segr3 = clamp_seg(f.e[i], f.f[i], jpg.size());
                            if (segr3.second > segr3.first) {
                                std::vector<double> seg3(jpg.begin() + segr3.first, jpg.begin() + segr3.second);
                                int mini = (int)(std::min_element(seg3.begin(), seg3.end()) - seg3.begin());
                                f.dn[i] = mini + f.e[i];
                                if (f.dn[i] > abs_min_dn) f.dn[i] = abs_min_dn;
                            }
                        }
                    }
                }
            }
        }
        // ---- correct w-point ----
        if (corr_w && f.w[i] >= 0 && f.f[i] >= 0) {
            if (f.w[i] > f.f[i]) f.w[i] = f.f[i];
        }
        if (corr_w && f.w[i] >= 0 && f.e[i] >= 0) {
            if (f.w[i] < f.e[i] && f.e[i] < f.f[i]) {
                auto segr = clamp_seg(f.e[i], f.f[i], vpg.size());
                if (segr.second > segr.first) {
                    int maxi = segr.first; double maxv = -1e300;
                    for (int k = segr.first; k < segr.second; ++k) if (vpg[k] > maxv) { maxv = vpg[k]; maxi = k; }
                    f.w[i] = maxi;
                }
            }
        }
        // ---- correct v & w ----
        if (corr_v && corr_w && f.v[i] >= 0 && f.e[i] >= 0 && f.v[i] > f.e[i]) {
            if (f.u[i] >= 0 && f.u[i] < f.e[i]) {
                auto segr = clamp_seg(f.u[i], f.e[i], vpg.size());
                if (segr.second > segr.first) {
                    int mini = segr.first; double minv = 1e300;
                    for (int k = segr.first; k < segr.second; ++k) if (vpg[k] < minv) { minv = vpg[k]; mini = k; }
                    f.v[i] = mini;
                    if (f.f[i] >= 0 && f.v[i] < f.f[i]) {
                        auto segr2 = clamp_seg(f.v[i], f.f[i], vpg.size());
                        if (segr2.second > segr2.first) {
                            std::vector<double> seg(vpg.begin() + segr2.first, vpg.begin() + segr2.second);
                            PeakInfo pk = find_peaks(seg, 0, 0.0);
                            if (!pk.pos.empty()) f.w[i] = pk.pos[0] + f.v[i];
                        }
                    }
                }
            }
        }
        // ---- correct f-point ----
        if (corr_f && f.e[i] >= 0) {
            if (i + 1 < (int)f.on.size() && f.on[i + 1] > f.on[i]) {
                int temp_end = (int)((double)(f.on[i + 1] - f.on[i]) * 0.8);
                auto segr = clamp_seg(f.e[i], f.on[i] + temp_end, apg.size());
                if (segr.second > segr.first) {
                    std::vector<double> temp_seg(apg.begin() + segr.first, apg.begin() + segr.second);
                    int min_f = (int)(std::min_element(temp_seg.begin(), temp_seg.end()) - temp_seg.begin()) + f.e[i];
                    if (f.w[i] >= 0 && f.f[i] >= 0 && f.w[i] > f.f[i]) f.f[i] = min_f;
                }
            }
        }
    }
    // ---- correct diastolic peak ----
    if (corr_dp) {
        std::vector<int> dp2;
        get_diastolic_peak(ppg, vpg, f.on, f.dn, f.e, dp2);
        for (size_t i = 0; i < f.dp.size() && i < dp2.size(); ++i) f.dp[i] = dp2[i];
    }
}

// ============================================================
// biomarkers
// ============================================================
namespace {

struct PulseBM {
    double dn, dp; double Tdn, Tdp;
    double u, v, w; double Tu, Tv, Tw;
    double a, b, c, d, e, f; double Ta, Tb, Tc, Td, Te, Tf;
    double p1, p2; double Tp1, Tp2;
    double peak_value, peak_time, next_peak_value, next_peak_time;
    double ons_v0, ons_v1, ons_t0, ons_t1;
    double sample_rate;
    std::vector<double> seg_ppg, seg_vpg, seg_apg, seg_jpg;
};

double getSysTime_from_val(const PulseBM& bm, double val) {
    int idx_ons = (int)(bm.ons_t0 * bm.sample_rate);
    int idx_peak = (int)(bm.peak_time * bm.sample_rate);
    int idx = idx_peak - idx_ons;
    int hi = std::min(idx, (int)bm.seg_ppg.size());
    int bi = 0; double bd = 1e300;
    for (int i = 0; i < hi; ++i) { double dd = std::fabs(bm.seg_ppg[i] - val); if (dd < bd) { bd = dd; bi = i; } }
    return bi + idx_ons;
}
double getDiaTime_from_val(const PulseBM& bm, double val) {
    int idx_ons_left = (int)(bm.ons_t0 * bm.sample_rate);
    int idx_ons_right = (int)(bm.ons_t1 * bm.sample_rate);
    int idx_peak = (int)(bm.peak_time * bm.sample_rate);
    int idx = idx_peak - idx_ons_left;
    int idx2 = idx_ons_right - idx_ons_left;
    int lo = std::min(idx, (int)bm.seg_ppg.size());
    int hi = std::min(idx2, (int)bm.seg_ppg.size());
    if (hi <= lo) return idx_peak;
    int bi = 0; double bd = 1e300;
    for (int i = lo; i < hi; ++i) { double dd = std::fabs(bm.seg_ppg[i] - val); if (dd < bd) { bd = dd; bi = i; } }
    // pyPPG: vec_data = seg[idx:idx2], t_val = index within vec_data, t_data = t_val + idx_peak
    return (bi - lo) + idx_peak;
}

double fn_Tpi(const PulseBM& b) { return b.ons_t1 - b.ons_t0; }
double fn_Tpp(const PulseBM& b) { return b.next_peak_time - b.peak_time; }
double fn_Tsys(const PulseBM& b) { return b.Tdn; }
double fn_Tdia(const PulseBM& b) { return fn_Tpi(b) - b.Tdn; }
double fn_Tsp(const PulseBM& b) { return b.peak_time - b.ons_t0; }
double fn_Tdp(const PulseBM& b) { return b.Tdp; }
double fn_deltaT(const PulseBM& b) { return b.Tdp - fn_Tsp(b); }
double sys_width_d(const PulseBM& b, double d) {
    double val = (d / 100.0) * (b.peak_value - b.ons_v0) + b.ons_v0;
    double t = getSysTime_from_val(b, val);
    return b.peak_time - t / b.sample_rate;
}
double dia_width_d(const PulseBM& b, double d) {
    double val = (d / 100.0) * (b.peak_value - b.ons_v1) + b.ons_v1;
    double t = getDiaTime_from_val(b, val);
    return t / b.sample_rate - b.peak_time;
}
double fn_Asp(const PulseBM& b) { return b.peak_value - b.ons_v0; }
double biomarkerSample(const std::vector<double>& values, double index) {
    if (!std::isfinite(index) || index < 0 || index >= values.size()) return std::nan("");
    return values[static_cast<size_t>(index)];
}
double fn_Adn(const PulseBM& b) { return biomarkerSample(b.seg_ppg, b.dn) - b.ons_v0; }
double fn_Adp(const PulseBM& b) { return biomarkerSample(b.seg_ppg, b.dp) - b.ons_v0; }
double fn_Aoff(const PulseBM& b) { return b.ons_v1 - b.ons_v0; }
// PPG 已经滤波并可能包含负 DC 偏移，面积必须相对于本搏两端的线性基线计算。
// 仅积分高于基线的脉搏面积，保持 AUCpi=AUCsys+AUCdia，且沿用原来的 x10 峰高/周期归一化尺度。
double normalized_pulse_area(const PulseBM& b, int first, int last) {
    const int length = static_cast<int>(b.seg_ppg.size());
    if (length <= 0 || first < 0 || last > length || last <= first ||
        !std::isfinite(b.ons_v0) || !std::isfinite(b.ons_v1) ||
        !std::isfinite(b.peak_value) || !std::isfinite(b.peak_time) ||
        !std::isfinite(b.sample_rate) || b.sample_rate <= 0) return std::nan("");
    const double peakSample = (b.peak_time - b.ons_t0) * b.sample_rate;
    if (peakSample < 0 || peakSample >= length) return std::nan("");
    const double slope = (b.ons_v1 - b.ons_v0) / length;
    const double peakBaseline = b.ons_v0 + slope * peakSample;
    const double peakHeight = b.peak_value - peakBaseline;
    if (!std::isfinite(peakHeight) || peakHeight <= 0) return std::nan("");
    double sum = 0;
    for (int t = first; t < last; ++t) {
        const double aboveBaseline = b.seg_ppg[t] - (b.ons_v0 + slope * t);
        if (!std::isfinite(aboveBaseline)) return std::nan("");
        sum += std::max(0.0, aboveBaseline);
    }
    return 10.0 * sum / (peakHeight * length);
}
double fn_AUCpi(const PulseBM& b) {
    return normalized_pulse_area(b, 0, static_cast<int>(b.seg_ppg.size()));
}
double fn_AUCsys(const PulseBM& b) {
    if (!std::isfinite(b.dn)) return std::nan("");
    return normalized_pulse_area(b, 0, static_cast<int>(b.dn));
}
double fn_AUCdia(const PulseBM& b) {
    if (!std::isfinite(b.dn)) return std::nan("");
    return normalized_pulse_area(b, static_cast<int>(b.dn), static_cast<int>(b.seg_ppg.size()));
}
double fn_IPR(const PulseBM& b) { return 60.0 / fn_Tpp(b); }
double fn_TsysTdia(const PulseBM& b) { return fn_Tsys(b) / fn_Tdia(b); }
double fn_IPA(const PulseBM& b) { return fn_AUCdia(b) / fn_AUCsys(b); }
double fn_Tu(const PulseBM& b) { return b.Tu; }
double fn_Tv(const PulseBM& b) { return b.Tv; }
double fn_Tw(const PulseBM& b) { return b.Tw; }
double fn_Ta(const PulseBM& b) { return b.Ta; }
double fn_Tb(const PulseBM& b) { return b.Tb; }
double fn_Tc(const PulseBM& b) { return b.Tc; }
double fn_Td(const PulseBM& b) { return b.Td; }
double fn_Te(const PulseBM& b) { return b.Te; }
double fn_Tf(const PulseBM& b) { return b.Tf; }
double fn_Tbc(const PulseBM& b) { return b.Tc - b.Tb; }
double fn_Tbd(const PulseBM& b) { return b.Td - b.Tb; }
double fn_Tp1(const PulseBM& b) { return b.Tp1; }
double fn_Tp2(const PulseBM& b) { return b.Tp2; }
double fn_Tp1dp(const PulseBM& b) { return (b.dp - b.p1) / b.sample_rate; }
double fn_Tp2dp(const PulseBM& b) { return (b.dp - b.p2) / b.sample_rate; }
double fn_ratio(double num, double den) { return den != 0 ? num / den : std::nan(""); }

struct BM {
    const char* name;
    int cat; // 0 ppg_sig, 1 sig_ratios, 2 ppg_derivs, 3 derivs_ratios
    double (*fn)(const PulseBM&);
};

const BM kBiomarkers[] = {
    // ---- ppg_sig (cat 0) ----
    {"Tpi",0,fn_Tpi},{"Tpp",0,fn_Tpp},{"Tsys",0,fn_Tsys},{"Tdia",0,fn_Tdia},
    {"Tsp",0,fn_Tsp},{"Tdp",0,fn_Tdp},{"deltaT",0,fn_deltaT},
    {"Tsw10",0,[](const PulseBM& b){return sys_width_d(b,10);}},
    {"Tsw25",0,[](const PulseBM& b){return sys_width_d(b,25);}},
    {"Tsw33",0,[](const PulseBM& b){return sys_width_d(b,33);}},
    {"Tsw50",0,[](const PulseBM& b){return sys_width_d(b,50);}},
    {"Tsw66",0,[](const PulseBM& b){return sys_width_d(b,66);}},
    {"Tsw75",0,[](const PulseBM& b){return sys_width_d(b,75);}},
    {"Tsw90",0,[](const PulseBM& b){return sys_width_d(b,90);}},
    {"Tdw10",0,[](const PulseBM& b){return dia_width_d(b,10);}},
    {"Tdw25",0,[](const PulseBM& b){return dia_width_d(b,25);}},
    {"Tdw33",0,[](const PulseBM& b){return dia_width_d(b,33);}},
    {"Tdw50",0,[](const PulseBM& b){return dia_width_d(b,50);}},
    {"Tdw66",0,[](const PulseBM& b){return dia_width_d(b,66);}},
    {"Tdw75",0,[](const PulseBM& b){return dia_width_d(b,75);}},
    {"Tdw90",0,[](const PulseBM& b){return dia_width_d(b,90);}},
    {"Tpw10",0,[](const PulseBM& b){return sys_width_d(b,10)+dia_width_d(b,10);}},
    {"Tpw25",0,[](const PulseBM& b){return sys_width_d(b,25)+dia_width_d(b,25);}},
    {"Tpw33",0,[](const PulseBM& b){return sys_width_d(b,33)+dia_width_d(b,33);}},
    {"Tpw50",0,[](const PulseBM& b){return sys_width_d(b,50)+dia_width_d(b,50);}},
    {"Tpw66",0,[](const PulseBM& b){return sys_width_d(b,66)+dia_width_d(b,66);}},
    {"Tpw75",0,[](const PulseBM& b){return sys_width_d(b,75)+dia_width_d(b,75);}},
    {"Tpw90",0,[](const PulseBM& b){return sys_width_d(b,90)+dia_width_d(b,90);}},
    {"Asp",0,fn_Asp},{"Adn",0,fn_Adn},{"Adp",0,fn_Adp},{"Aoff",0,fn_Aoff},
    {"AUCpi",0,fn_AUCpi},{"AUCsys",0,fn_AUCsys},{"AUCdia",0,fn_AUCdia},
    // ---- sig_ratios (cat 1) ----
    {"IPR",1,fn_IPR},{"Tsys/Tdia",1,fn_TsysTdia},
    {"Tpw25/Tpi",1,[](const PulseBM& b){return (sys_width_d(b,25)+dia_width_d(b,25))/fn_Tpi(b);}},
    {"Tpw50/Tpi",1,[](const PulseBM& b){return (sys_width_d(b,50)+dia_width_d(b,50))/fn_Tpi(b);}},
    {"Tpw75/Tpi",1,[](const PulseBM& b){return (sys_width_d(b,75)+dia_width_d(b,75))/fn_Tpi(b);}},
    {"Tpw25/Tsp",1,[](const PulseBM& b){return (sys_width_d(b,25)+dia_width_d(b,25))/fn_Tsp(b);}},
    {"Tpw50/Tsp",1,[](const PulseBM& b){return (sys_width_d(b,50)+dia_width_d(b,50))/fn_Tsp(b);}},
    {"Tpw75/Tsp",1,[](const PulseBM& b){return (sys_width_d(b,75)+dia_width_d(b,75))/fn_Tsp(b);}},
    {"Tdw10/Tsw10",1,[](const PulseBM& b){return dia_width_d(b,10)/sys_width_d(b,10);}},
    {"Tdw25/Tsw25",1,[](const PulseBM& b){return dia_width_d(b,25)/sys_width_d(b,25);}},
    {"Tdw33/Tsw33",1,[](const PulseBM& b){return dia_width_d(b,33)/sys_width_d(b,33);}},
    {"Tdw50/Tsw50",1,[](const PulseBM& b){return dia_width_d(b,50)/sys_width_d(b,50);}},
    {"Tdw66/Tsw66",1,[](const PulseBM& b){return dia_width_d(b,66)/sys_width_d(b,66);}},
    {"Tdw75/Tsw75",1,[](const PulseBM& b){return dia_width_d(b,75)/sys_width_d(b,75);}},
    {"Tdw90/Tsw90",1,[](const PulseBM& b){return dia_width_d(b,90)/sys_width_d(b,90);}},
    {"Tsp/Tpi",1,[](const PulseBM& b){return fn_Tsp(b)/fn_Tpi(b);}},
    {"Asp/Aoff",1,[](const PulseBM& b){return fn_Asp(b)/b.ons_v1;}},
    {"Adp/Asp",1,[](const PulseBM& b){return fn_Adp(b)/fn_Asp(b);}},
    {"IPA",1,fn_IPA},
    {"Tsp/Asp",1,[](const PulseBM& b){return fn_Tsp(b)/fn_Asp(b);}},
    {"Asp/deltaT",1,[](const PulseBM& b){return fn_Asp(b)/(b.Tdp-fn_Tsp(b));}},
    {"Asp/(Tpi-Tsp)",1,[](const PulseBM& b){return fn_Asp(b)/(fn_Tpi(b)-fn_Tsp(b));}},
    // ---- ppg_derivs (cat 2) ----
    {"Tu",2,fn_Tu},{"Tv",2,fn_Tv},{"Tw",2,fn_Tw},{"Ta",2,fn_Ta},{"Tb",2,fn_Tb},
    {"Tc",2,fn_Tc},{"Td",2,fn_Td},{"Te",2,fn_Te},{"Tf",2,fn_Tf},
    {"Tb-c",2,fn_Tbc},{"Tb-d",2,fn_Tbd},{"Tp1",2,fn_Tp1},{"Tp2",2,fn_Tp2},
    {"Tp1-dp",2,fn_Tp1dp},{"Tp2-dp",2,fn_Tp2dp},
    // ---- derivs_ratios (cat 3) ----
    {"Tu/Tpi",3,[](const PulseBM& b){return b.Tu/fn_Tpp(b);}},
    {"Tv/Tpi",3,[](const PulseBM& b){return b.Tv/fn_Tpp(b);}},
    {"Tw/Tpi",3,[](const PulseBM& b){return b.Tw/fn_Tpp(b);}},
    {"Ta/Tpi",3,[](const PulseBM& b){return b.Ta/fn_Tpp(b);}},
    {"Tb/Tpi",3,[](const PulseBM& b){return b.Tb/fn_Tpp(b);}},
    {"Tc/Tpi",3,[](const PulseBM& b){return b.Tc/fn_Tpp(b);}},
    {"Td/Tpi",3,[](const PulseBM& b){return b.Td/fn_Tpp(b);}},
    {"Te/Tpi",3,[](const PulseBM& b){return b.Te/fn_Tpp(b);}},
    {"Tf/Tpi",3,[](const PulseBM& b){return b.Tf/fn_Tpp(b);}},
    {"(Tu-Ta)/Tpi",3,[](const PulseBM& b){return (b.Tu-b.Ta)/fn_Tpi(b);}},
    {"(Tv-Tb)/Tpi",3,[](const PulseBM& b){return (b.Tv-b.Tb)/fn_Tpi(b);}},
    {"Au/Asp",3,[](const PulseBM& b){return biomarkerSample(b.seg_vpg, b.u)/b.peak_value;}},
    {"Av/Au",3,[](const PulseBM& b){return biomarkerSample(b.seg_vpg, b.v)/biomarkerSample(b.seg_vpg, b.u);}},
    {"Aw/Au",3,[](const PulseBM& b){return biomarkerSample(b.seg_vpg, b.w)/biomarkerSample(b.seg_vpg, b.u);}},
    {"Ab/Aa",3,[](const PulseBM& b){return biomarkerSample(b.seg_apg, b.b)/biomarkerSample(b.seg_apg, b.a);}},
    {"Ac/Aa",3,[](const PulseBM& b){return biomarkerSample(b.seg_apg, b.c)/biomarkerSample(b.seg_apg, b.a);}},
    {"Ad/Aa",3,[](const PulseBM& b){return biomarkerSample(b.seg_apg, b.d)/biomarkerSample(b.seg_apg, b.a);}},
    {"Ae/Aa",3,[](const PulseBM& b){return biomarkerSample(b.seg_apg, b.e)/biomarkerSample(b.seg_apg, b.a);}},
    {"Af/Aa",3,[](const PulseBM& b){return biomarkerSample(b.seg_apg, b.f)/biomarkerSample(b.seg_apg, b.a);}},
    {"Ap2/Ap1",3,[](const PulseBM& b){return biomarkerSample(b.seg_ppg, b.p2)/biomarkerSample(b.seg_ppg, b.p1);}},
    {"(Ac-Ab)/Aa",3,[](const PulseBM& b){return (biomarkerSample(b.seg_apg, b.c)-biomarkerSample(b.seg_apg, b.b))/biomarkerSample(b.seg_apg, b.a);}},
    {"(Ad-Ab)/Aa",3,[](const PulseBM& b){return (biomarkerSample(b.seg_apg, b.d)-biomarkerSample(b.seg_apg, b.b))/biomarkerSample(b.seg_apg, b.a);}},
    {"AGI",3,[](const PulseBM& b){double Aa=biomarkerSample(b.seg_apg, b.a),Ab=biomarkerSample(b.seg_apg, b.b),Ac=biomarkerSample(b.seg_apg, b.c),Ad=biomarkerSample(b.seg_apg, b.d),Ae=biomarkerSample(b.seg_apg, b.e);return (Ab-Ac-Ad-Ae)/Aa;}},
    {"AGImod",3,[](const PulseBM& b){double Aa=biomarkerSample(b.seg_apg, b.a),Ab=biomarkerSample(b.seg_apg, b.b),Ac=biomarkerSample(b.seg_apg, b.c),Ad=biomarkerSample(b.seg_apg, b.d);return (Ab-Ac-Ad)/Aa;}},
    {"AGIinf",3,[](const PulseBM& b){double Aa=biomarkerSample(b.seg_apg, b.a),Ab=biomarkerSample(b.seg_apg, b.b),Ae=biomarkerSample(b.seg_apg, b.e);return (Ab-Ae)/Aa;}},
    {"AI",3,[](const PulseBM& b){return (biomarkerSample(b.seg_ppg, b.p2)-biomarkerSample(b.seg_ppg, b.p1))/b.peak_value;}},
    {"RIp1",3,[](const PulseBM& b){return fn_Adp(b)/biomarkerSample(b.seg_ppg, b.p2);}}, // pyPPG bug: RIp1 maps to getRIp2
    {"RIp2",3,[](const PulseBM& b){return fn_Adp(b)/biomarkerSample(b.seg_ppg, b.p2);}},
    {"SC",3,[](const PulseBM& b){double idx=fn_Tsp(b)*b.sample_rate; double ddxSPA=biomarkerSample(b.seg_apg, idx); double SPA=fn_Asp(b); double MS=biomarkerSample(b.seg_ppg, b.u); return ddxSPA/((SPA-MS)/SPA);}},
    {"IPAD",3,[](const PulseBM& b){return fn_AUCdia(b)/fn_AUCsys(b)+fn_ratio(biomarkerSample(b.seg_apg, b.d),biomarkerSample(b.seg_apg, b.a));}},
};
const int kNumBiomarkers = (int)(sizeof(kBiomarkers) / sizeof(kBiomarkers[0]));

} // anon ns

// ============================================================
// public pipeline API
// ============================================================

// Idempotent signal preparation shared by fiducial and biomarker stages.
//
// pyPPG's whole chain (Preprocess -> fiducials -> biomarkers) operates on the
// band-pass filtered + smoothed signal. When the caller runs the pipeline with
// filtering=false, `s.ppg` still carries a DC offset (~985) plus broadband noise,
// while the derivatives are raw gradients. The fiducial detectors below are
// corrected to run on clean signals, but `analyze_biomarkers` must sample the
// *same* clean signal for its amplitude biomarkers (Asp/Adn/Adp/Aoff/Au/Ac/AI/
// RI/SC/AGI/AUC/...), otherwise those values are garbage. We therefore expose a
// single `prepare_clean_signals()` helper and use it in both stages.
//
// A DC-offset detector keeps this idempotent: an already-filtered signal has
// |dc| ~ 0 (a few units), while a raw signal has |dc| >> 10*spread, so the
// filtering=true path is left unchanged.
static PpgSignals prepare_clean_signals(const PpgSignals& s) {
    PpgSignals work = s;
    if (s.ppg.empty()) return work;
    double dc = 0.0;
    for (double v : s.ppg) dc += v;
    dc /= (double)s.ppg.size();
    double spread = 0.0;
    for (double v : s.ppg) spread += (v - dc) * (v - dc);
    spread = std::sqrt(spread / (double)s.ppg.size());
    if (spread > 0.0 && std::fabs(dc) > spread * 10.0) {
        std::vector<double> b, a;
        cheby2_bandpass(4, 20, 0.5000001, 12.0, s.fs, b, a);
        work.ppg = filtfilt(b, a, s.ppg);
        if (s.fs >= 75.0) {
            int win = (int)std::lround(s.fs * 50.0 / 1000.0);
            std::vector<double> B(win, 1.0 / win);
            work.ppg = filtfilt(B, { 1.0 }, work.ppg);
        }
        if (s.fs >= 150.0) {
            int win = (int)std::lround(s.fs * 10.0 / 1000.0);
            std::vector<double> B(win, 1.0 / win);
            work.vpg = filtfilt(B, { 1.0 }, gradient(work.ppg));
            work.apg = filtfilt(B, { 1.0 }, gradient(work.vpg));
            work.jpg = filtfilt(B, { 1.0 }, gradient(work.apg));
        } else {
            work.vpg = gradient(work.ppg);
            work.apg = gradient(work.vpg);
            work.jpg = gradient(work.apg);
        }
    }
    return work;
}

Fiducials analyze_fiducials(const PpgSignals& s) {
    Fiducials f;
    PpgSignals work = prepare_clean_signals(s);
    std::vector<int> peaks, onsets;
    double med_hr = 0;
    get_peak_onset(work.ppg, s.fs, peaks, onsets, med_hr);
    f.medianHr = med_hr;
    if (peaks.empty() || onsets.size() < 2) { f.pulseRateBpm = 0; f.nPulses = 0; return f; }
    // pyPPG merges len(peaks) rows (on/sp carry one extra entry: N onsets, N-1 pulses),
    // runs correction over all rows, then drops the last row.
    std::vector<int> on_all = onsets;   // N
    std::vector<int> sp_all = peaks;    // N
    int npw = (int)onsets.size() - 1;   // N-1 pulses
    std::vector<int> dn;
    get_dicrotic_notch(work.ppg, s.fs, sp_all, on_all, dn);
    std::vector<int> u, v, w;
    get_vpg_fiducials(work.vpg, on_all, u, v, w);
    std::vector<int> a, b, c, d, e, ff;
    get_apg_fiducials(work.ppg, work.apg, work.jpg, on_all, sp_all, s.fs, a, b, c, d, e, ff);
    std::vector<int> p1, p2;
    get_jpg_fiducials(work.jpg, on_all, b, c, d, p1, p2);
    std::vector<int> dp;
    get_diastolic_peak(work.ppg, work.vpg, on_all, dn, e, dp);
    f.on = on_all;
    f.sp = sp_all;
    f.off = std::vector<int>(on_all.begin() + 1, on_all.end());
    f.dn = dn; f.dp = dp; f.u = u; f.v = v; f.w = w;
    f.a = a; f.b = b; f.c = c; f.d = d; f.e = e; f.f = ff;
    f.p1 = p1; f.p2 = p2;
    // correction (no onset correction: pyPPG's on-branch always raises in Python)
    correct_fiducials(work.ppg, work.vpg, work.apg, work.jpg, s.fs, true, true, true, true, true, f);
    // drop last row -> on/sp/off have N-1 entries
    f.on.resize(npw);
    f.sp.resize(npw);
    f.off.resize(npw);
    validate_pulse_morphology(work, f);
    f.nPulses = (int)f.on.size();
    if (f.on.size() >= 2) {
        std::vector<double> ibi;
        for (size_t i = 1; i < f.on.size(); ++i) ibi.push_back((double)(f.on[i] - f.on[i - 1]) / s.fs);
        if (!ibi.empty()) f.pulseRateBpm = 60.0 / median(ibi);
    }
    return f;
}

BmResult analyze_biomarkers(const PpgSignals& s, const Fiducials& fp, bool) {
    BmResult r;
    r.nPulses = fp.nPulses;
    r.pulseRateBpm = fp.pulseRateBpm;
    // Sample amplitudes from the SAME cleaned signals the fiducial stage used.
    // pyPPG computes fiducials and biomarkers on one filtered signal; sampling the
    // raw (DC-offset) signal here would corrupt every amplitude biomarker.
    PpgSignals sig = prepare_clean_signals(s);
    const int npw = (int)fp.on.size();
    // per-pulse values [kBiomarkers][npw]
    std::vector<std::vector<double>> vals(kNumBiomarkers, std::vector<double>(npw, std::nan("")));
    for (int i = 0; i < npw; ++i) {
        int onset = fp.on[i];
        int offset = fp.off[i];
        if (offset <= onset) continue;
        // find peaks of sp inside (onset, offset): python requires exactly one
        std::vector<int> peak_c;
        for (int p : fp.sp) if (p > onset && p < offset) peak_c.push_back(p);
        if (peak_c.size() != 1) continue;
        int peak = peak_c[0];
        double peak_value = sig.ppg[peak];
        double peak_time = (double)peak / sig.fs;
        double onset_value = sig.ppg[onset];
        double onset_time = (double)onset / sig.fs;
        if (peak_value - onset_value == 0.0) continue;
        double offset_value = sig.ppg[offset];
        double offset_time = (double)offset / sig.fs;
        int idx = -1;
        for (size_t k = 0; k < fp.sp.size(); ++k) if (fp.sp[k] == peak) { idx = (int)k; break; }
        if (idx < 0) continue;
        // python: next_peak undefined when idx+1 >= len(peaks) -> row skipped
        if (idx + 1 >= (int)fp.sp.size()) continue;
        double next_peak_value = sig.ppg[fp.sp[idx + 1]];
        double next_peak_time = (double)fp.sp[idx + 1] / sig.fs;

        PulseBM b;
        b.sample_rate = sig.fs;
        b.seg_ppg.assign(sig.ppg.begin() + onset, sig.ppg.begin() + offset);
        b.seg_vpg.assign(sig.vpg.begin() + onset, sig.vpg.begin() + offset);
        b.seg_apg.assign(sig.apg.begin() + onset, sig.apg.begin() + offset);
        b.seg_jpg.assign(sig.jpg.begin() + onset, sig.jpg.begin() + offset);
        b.peak_value = peak_value; b.peak_time = peak_time;
        b.next_peak_value = next_peak_value; b.next_peak_time = next_peak_time;
        b.ons_v0 = onset_value; b.ons_v1 = offset_value;
        b.ons_t0 = onset_time;  b.ons_t1 = offset_time;

        // fiducials relative to onset (replicate BmExctator)
        double dn = fp.dn[i] >= 0 ? (double)(fp.dn[i] - onset) : std::nan("");
        double dp = fp.dp[i] >= 0 ? (double)(fp.dp[i] - onset) : std::nan("");
        b.dn = dn; b.dp = dp; b.Tdn = dn / s.fs; b.Tdp = dp / s.fs;
        double u = fp.u[i] >= 0 ? (double)(fp.u[i] - onset) : std::nan("");
        double v = fp.v[i] >= 0 ? (double)(fp.v[i] - onset) : std::nan("");
        double w = fp.w[i] >= 0 ? (double)(fp.w[i] - onset) : std::nan("");
        b.u = u; b.v = v; b.w = w; b.Tu = u / s.fs; b.Tv = v / s.fs; b.Tw = w / s.fs;
        double a_ = fp.a[i] >= 0 ? (double)(fp.a[i] - onset) : std::nan("");
        double bb_ = fp.b[i] >= 0 ? (double)(fp.b[i] - onset) : std::nan("");
        double c_ = fp.c[i] >= 0 ? (double)(fp.c[i] - onset) : std::nan("");
        double d_ = fp.d[i] >= 0 ? (double)(fp.d[i] - onset) : std::nan("");
        double e_ = fp.e[i] >= 0 ? (double)(fp.e[i] - onset) : std::nan("");
        double ff_ = fp.f[i] >= 0 ? (double)(fp.f[i] - onset) : std::nan("");
        b.a = a_; b.b = bb_; b.c = c_; b.d = d_; b.e = e_; b.f = ff_;
        b.Ta = a_ / s.fs; b.Tb = bb_ / s.fs; b.Tc = c_ / s.fs; b.Td = d_ / s.fs; b.Te = e_ / s.fs; b.Tf = ff_ / s.fs;
        double p1_ = fp.p1[i] >= 0 ? (double)(fp.p1[i] - onset) : std::nan("");
        double p2_ = fp.p2[i] >= 0 ? (double)(fp.p2[i] - onset) : std::nan("");
        b.p1 = p1_; b.p2 = p2_; b.Tp1 = p1_ / s.fs; b.Tp2 = p2_ / s.fs;

        for (int k = 0; k < kNumBiomarkers; ++k) {
            try {
                vals[k][i] = kBiomarkers[k].fn(b);
            } catch (...) { vals[k][i] = std::nan(""); }
        }
    }
    // statistics per biomarker (matching pyPPG get_statistics)
    for (int k = 0; k < kNumBiomarkers; ++k) {
        std::vector<double> data;
        for (double x : vals[k]) if (std::isfinite(x)) data.push_back(x);
        r.names.push_back(kBiomarkers[k].name);
        r.mean.push_back(mean(data));
        r.median.push_back(median(data));
        r.stdv.push_back(stddev_pop(data));
        r.p25.push_back(percentile(data, 25));
        r.p75.push_back(percentile(data, 75));
        r.iqr.push_back(percentile(data, 75) - percentile(data, 25));
        r.skew.push_back(skew_bc(data));
        r.kurtosis.push_back(kurtosis_bc(data));
        r.madv.push_back(mad(data));
    }
    return r;
}

AnalysisResult run_pipeline(const std::vector<double>& raw, double fs, bool filtering,
                            double fL, double fH, int order) {
    AnalysisResult res;
    res.sig = preprocess(raw, fs, filtering, fL, fH, order, 50, 10, 10, 10);
    res.fp = analyze_fiducials(res.sig);
    res.bm = analyze_biomarkers(res.sig, res.fp);
    return res;
}

} // namespace ppg

