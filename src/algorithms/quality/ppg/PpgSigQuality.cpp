/*
 * PpgSigQuality.cpp — PPG 信号质量评估（templatematch + ho2025/ICI）的 C++ 实现
 *
 * 算法逐函数对照 NeuroKit2 v0.2.13：
 *   nk.ppg_clean(method="elgendi")          -> cleanElgendi()          [scipy butter(2,[0.5,8],'band') + sosfiltfilt]
 *   nk.ppg_findpeaks(method="elgendi")      -> elgendiPeaks()          [_ppg_findpeaks_elgendi]
 *   nk.ppg_findpeaks(method="charlton")     -> charltonPeaks()         [_ppg_findpeaks_charlton / MSPTDfastv2]
 *   nk.ppg_quality(method="templatematch")  -> templatematchQuality()
 *   nk.ppg_quality(method="ho2025")         -> iciQuality()
 *
 * 仅依赖 C++11 标准库。数值实现已与 NeuroKit2 逐点比对验证，
 * 清洗信号与 scipy.sosfiltfilt 最大差 1e-8，详见同目录 README.md。
 */
#include "xyshare/algorithms/quality/ppg/PpgSigQuality.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace ppgsigquality {
namespace {

typedef std::vector<double> Vec;
typedef std::complex<double> Cpx;

const double kPi = 3.14159265358979323846;

/** assess() 可接受的最短长度（秒）。NeuroKit2 signal_cyclesegment 要求 >= 4 s。
 *  minRequiredSeconds() / minRequiredSamples() 同步使用该值，勿单独修改。 */
const int kMinAssessSeconds = 4;

// ---------------------------------------------------------------- 基础工具

/** 四舍五入到偶数（numpy.rint） */
double rintEven(double v) { return std::nearbyint(v); }

double meanOf(const Vec& v) {
    if (v.empty()) return 0.0;
    double s = 0.0;
    for (double x : v) s += x;
    return s / static_cast<double>(v.size());
}

/** 均值滤波，等价 scipy.ndimage.uniform_filter1d(x, size, mode="nearest")
 *  窗口对输出 i 为 [i-left, i-left+size-1]，left = size/2，越界按最近邻取值 */
Vec boxcarNearest(const Vec& x, int size) {
    const int n = static_cast<int>(x.size());
    if (size <= 0 || n == 0) return x;
    Vec prefix(n + 1, 0.0);
    for (int i = 0; i < n; ++i) prefix[i + 1] = prefix[i] + x[i];
    const int left = size / 2;
    Vec out(n, 0.0);
    for (int i = 0; i < n; ++i) {
        const int s = i - left;
        const int e = s + size - 1;
        const int cs = std::max(0, std::min(s, n));
        const int ce = std::max(0, std::min(e + 1, n));
        double sum = prefix[ce] - prefix[cs];
        if (s < 0) sum += static_cast<double>(-s) * x[0];
        if (e >= n) sum += static_cast<double>(e - n + 1) * x[n - 1];
        out[i] = sum / static_cast<double>(size);
    }
    return out;
}

/** 去线性趋势，等价 scipy.signal.detrend(x, type="linear") */
Vec detrendLinear(const Vec& x) {
    const int n = static_cast<int>(x.size());
    Vec out(n, 0.0);
    if (n < 2) return out;
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (int i = 0; i < n; ++i) {
        sx += i;
        sy += x[i];
        sxx += static_cast<double>(i) * i;
        sxy += static_cast<double>(i) * x[i];
    }
    const double dn = static_cast<double>(n);
    const double denom = dn * sxx - sx * sx;
    const double slope = (std::fabs(denom) < 1e-30) ? 0.0 : (dn * sxy - sx * sy) / denom;
    const double intercept = (sy - slope * sx) / dn;
    for (int i = 0; i < n; ++i) out[i] = x[i] - (slope * i + intercept);
    return out;
}

/** 滑动均值（带 NaN 忽略），用于输出平滑；windowSec <= 0 时不做平滑 */
Vec smoothIgnoreNaN(const Vec& x, int fs, double windowSec) {
    const int n = static_cast<int>(x.size());
    if (windowSec <= 0 || fs <= 0 || n == 0) return x;
    int w = static_cast<int>(rintEven(windowSec * fs));
    if (w < 1) w = 1;
    const int left = w / 2;
    Vec prefix(n + 1, 0.0), cntPrefix(n + 1, 0.0);
    for (int i = 0; i < n; ++i) {
        const bool ok = std::isfinite(x[i]);
        prefix[i + 1] = prefix[i] + (ok ? x[i] : 0.0);
        cntPrefix[i + 1] = cntPrefix[i] + (ok ? 1.0 : 0.0);
    }
    Vec out(n, 0.0);
    for (int i = 0; i < n; ++i) {
        const int s = std::max(0, i - left);
        const int e = std::min(n - 1, i - left + w - 1);
        const double sum = prefix[e + 1] - prefix[s];
        const double cnt = cntPrefix[e + 1] - cntPrefix[s];
        out[i] = (cnt > 0) ? sum / cnt : 0.0;
    }
    return out;
}

// ------------------------------------------------------- 滤波器（Butterworth）

struct Biquad {
    double b0, b1, b2, a1, a2;
};

/** 设计 Butterworth 带通滤波器，等价 scipy.signal.butter(order, [f1,f2], 'band', fs, output='sos')
 *  返回若干个二阶节（a0 归一为 1），总增益分配到第一节 */
std::vector<Biquad> designButterBandpass(int order, double f1, double f2, double fs) {
    // 1) 模拟预畸变
    const double wa1 = 2.0 * fs * std::tan(kPi * f1 / fs);
    const double wa2 = 2.0 * fs * std::tan(kPi * f2 / fs);
    const double bw = wa2 - wa1;
    const double w0 = std::sqrt(wa1 * wa2);

    // 2) 模拟低通原型极点（截止 1 rad/s），再作低通->带通变换
    std::vector<Cpx> poles;
    for (int k = 0; k < order; ++k) {
        const double ang = kPi * (2.0 * k + order + 1) / (2.0 * order);
        const Cpx p = std::polar(1.0, ang);
        const Cpx disc = std::sqrt(bw * bw * p * p - 4.0 * w0 * w0);
        poles.push_back((bw * p + disc) / 2.0);
        poles.push_back((bw * p - disc) / 2.0);
    }
    // 3) 双线性变换（带通零点：order 个在 z=+1(直流)，order 个在 z=-1(Nyquist)）
    const double k2 = 2.0 * fs;
    std::vector<Cpx> zp, zz;
    for (const Cpx& p : poles) zp.push_back((k2 + p) / (k2 - p));
    for (int i = 0; i < order; ++i) zz.push_back(Cpx(1.0, 0.0));
    for (int i = 0; i < order; ++i) zz.push_back(Cpx(-1.0, 0.0));

    // 4) 增益归一：中心频率处幅度为 1（Butterworth 带通峰值增益）
    const double fc = std::sqrt(f1 * f2);
    const Cpx zc = std::polar(1.0, 2.0 * kPi * fc / fs);
    Cpx num(1.0, 0.0), den(1.0, 0.0);
    for (const Cpx& z : zz) num *= (Cpx(1.0, 0.0) - z / zc);
    for (const Cpx& p : zp) den *= (Cpx(1.0, 0.0) - p / zc);
    double gain = 1.0;
    const Cpx h0 = num / den;
    if (std::abs(h0) > 1e-30) gain = 1.0 / std::abs(h0);

    // 5) 共轭极点配对成二阶节（零点一个在 z=+1、一个在 z=-1 -> b = [1,0,-1]）
    std::vector<char> used(zp.size(), 0);
    std::vector<Biquad> sections;
    for (size_t i = 0; i < zp.size(); ++i) {
        if (used[i]) continue;
        size_t j = i;
        if (std::fabs(zp[i].imag()) > 1e-12) {  // 寻找共轭配对
            j = zp.size();
            for (size_t k = i + 1; k < zp.size(); ++k) {
                if (!used[k] && std::abs(zp[k] - std::conj(zp[i])) < 1e-9) { j = k; break; }
            }
        }
        Biquad s;
        if (j < zp.size()) {  // 二阶节
            used[i] = used[j] = 1;
            const Cpx sum = zp[i] + zp[j], prod = zp[i] * zp[j];
            s.a1 = -sum.real();
            s.a2 = prod.real();
            s.b0 = 1.0;
            s.b1 = 0.0;
            s.b2 = -1.0;
        } else {  // 实极点 -> 退化为一阶（用 b2=a2=0 表示）
            used[i] = 1;
            s.a1 = -zp[i].real();
            s.a2 = 0.0;
            s.b0 = 1.0;
            s.b1 = -1.0;
            s.b2 = 0.0;
        }
        sections.push_back(s);
    }
    if (!sections.empty()) {
        sections[0].b0 *= gain;
        sections[0].b1 *= gain;
        sections[0].b2 *= gain;
    }
    return sections;
}

/** 单向 IIR 滤波（Direct Form II Transposed）。
 *  @param z1Init/z2Init 各二阶节的初始状态（空 = 零初始状态） */
Vec sosFilt(const std::vector<Biquad>& sos, const Vec& x,
            const std::vector<double>& z1Init = std::vector<double>(),
            const std::vector<double>& z2Init = std::vector<double>()) {
    Vec y = x;
    for (size_t sIdx = 0; sIdx < sos.size(); ++sIdx) {
        const Biquad& s = sos[sIdx];
        double z1 = (sIdx < z1Init.size()) ? z1Init[sIdx] : 0.0;
        double z2 = (sIdx < z2Init.size()) ? z2Init[sIdx] : 0.0;
        for (size_t i = 0; i < y.size(); ++i) {
            const double xin = y[i];
            const double out = s.b0 * xin + z1;
            z1 = s.b1 * xin - s.a1 * out + z2;
            z2 = s.b2 * xin - s.a2 * out;
            y[i] = out;
        }
    }
    return y;
}

/** 阶跃响应稳态初始条件，等价 scipy.signal.sosfilt_zi
 *  各节按直流增益链式缩放（scipy: scale *= sum(b)/sum(a)） */
void sosFiltZi(const std::vector<Biquad>& sos, std::vector<double>& z1, std::vector<double>& z2) {
    const size_t ns = sos.size();
    z1.assign(ns, 0.0);
    z2.assign(ns, 0.0);
    double scale = 1.0;
    for (size_t s = 0; s < ns; ++s) {
        const Biquad& q = sos[s];
        const double det = 1.0 + q.a1 + q.a2;                       // a0 = 1
        if (std::fabs(det) < 1e-30) continue;
        const double B0 = q.b1 - q.a1 * q.b0;                       // B = b[1:] - a[1:]*b[0]
        const double B1 = q.b2 - q.a2 * q.b0;
        // 解 (I - companion(a)^T) zi = B  （2 阶节）
        z1[s] = scale * ((B0 + B1) / det);
        z2[s] = scale * (((1.0 + q.a1) * B1 - q.a2 * B0) / det);
        scale *= (q.b0 + q.b1 + q.b2) / det;                        // 该节直流增益
    }
}

/** 奇对称端点延伸，等价 scipy.signal._arraytools.odd_ext */
Vec oddExtend(const Vec& x, int pad) {
    const int n = static_cast<int>(x.size());
    if (pad <= 0 || n <= 1) return x;
    const int p = std::min(pad, n - 1);
    Vec out;
    out.reserve(n + 2 * p);
    for (int i = p; i >= 1; --i) out.push_back(2.0 * x[0] - x[i]);
    out.insert(out.end(), x.begin(), x.end());
    for (int i = n - 2; i >= n - 1 - p; --i) out.push_back(2.0 * x[n - 1] - x[i]);
    return out;
}

/** 零相位滤波（前向+反向），等价 scipy.signal.sosfiltfilt
 *  端部奇对称延伸 + 阶跃稳态初始条件，与 scipy 逐点一致 */
Vec sosFiltFilt(const std::vector<Biquad>& sos, const Vec& x, int padLen) {
    if (x.size() < 3) return x;
    const int p = std::min(padLen, static_cast<int>(x.size()) - 1);
    const Vec ext = oddExtend(x, p);

    std::vector<double> zi1, zi2;
    sosFiltZi(sos, zi1, zi2);

    // 前向：以 ext 首样本做稳态初始化
    const double x0 = ext[0];
    std::vector<double> a1(zi1.size()), a2(zi2.size());
    for (size_t i = 0; i < zi1.size(); ++i) {
        a1[i] = zi1[i] * x0;
        a2[i] = zi2[i] * x0;
    }
    Vec y = sosFilt(sos, ext, a1, a2);

    // 反向：以正向输出末样本做稳态初始化
    std::reverse(y.begin(), y.end());
    const double y0 = y[0];
    for (size_t i = 0; i < zi1.size(); ++i) {
        a1[i] = zi1[i] * y0;
        a2[i] = zi2[i] * y0;
    }
    y = sosFilt(sos, y, a1, a2);
    std::reverse(y.begin(), y.end());

    return Vec(y.begin() + p, y.end() - p);
}

// ------------------------------------------------------------- 峰检测（公共）

/** 局部极大值索引，等价 scipy.signal._local_maxima_1d（含平台处理） */
std::vector<int> localMaxima1d(const Vec& x) {
    const int n = static_cast<int>(x.size());
    std::vector<int> peaks;
    if (n < 3) return peaks;
    int i = 1;
    while (i < n - 1) {
        if (x[i - 1] < x[i]) {
            int ahead = i + 1;
            while (ahead < n && x[ahead] == x[i]) ++ahead;
            if (ahead < n && x[ahead] < x[i]) {
                peaks.push_back((i + ahead - 1) / 2);
                i = ahead;
            } else {
                i = ahead;
                continue;
            }
        }
        ++i;
    }
    return peaks;
}

/** 峰的 prominence，等价 scipy.signal.peak_prominences */
double prominenceOf(const Vec& x, int p) {
    const int n = static_cast<int>(x.size());
    double minLeft = x[p];
    for (int i = p - 1; i >= 0; --i) {
        if (x[i] > x[p]) break;
        if (x[i] < minLeft) minLeft = x[i];
    }
    double minRight = x[p];
    for (int i = p + 1; i < n; ++i) {
        if (x[i] > x[p]) break;
        if (x[i] < minRight) minRight = x[i];
    }
    return x[p] - std::max(minLeft, minRight);
}

// ------------------------------------------------- Elgendi 2013 峰检测

/** 等价 NeuroKit2 _ppg_findpeaks_elgendi（默认参数） */
std::vector<int> elgendiPeaks(const Vec& signal, int fs, double peakwindow = 0.111,
                              double beatwindow = 0.667, double beatoffset = 0.02,
                              double mindelay = 0.3) {
    const int n = static_cast<int>(signal.size());
    std::vector<int> result;
    if (n < 5) return result;

    // 负值置零后平方
    Vec sqrd(n, 0.0);
    for (int i = 0; i < n; ++i) sqrd[i] = (signal[i] < 0) ? 0.0 : signal[i] * signal[i];

    const int maPeakKernel = static_cast<int>(rintEven(peakwindow * fs));
    const int maBeatKernel = static_cast<int>(rintEven(beatwindow * fs));
    const Vec maPeak = boxcarNearest(sqrd, maPeakKernel);
    const Vec maBeat = boxcarNearest(sqrd, maBeatKernel);
    const double thr1Offset = beatoffset * meanOf(sqrd);

    // 波起止点
    std::vector<int> begWaves, endWaves;
    for (int i = 0; i + 1 < n; ++i) {
        const bool w0 = maPeak[i] > maBeat[i] + thr1Offset;
        const bool w1 = maPeak[i + 1] > maBeat[i + 1] + thr1Offset;
        if (!w0 && w1) begWaves.push_back(i);
        if (w0 && !w1) endWaves.push_back(i);
    }
    if (begWaves.empty() || endWaves.empty()) return result;
    endWaves.erase(std::remove_if(endWaves.begin(), endWaves.end(),
                                  [&](int e) { return e <= begWaves[0]; }),
                   endWaves.end());

    const int numWaves = static_cast<int>(std::min(begWaves.size(), endWaves.size()));
    const int minLen = static_cast<int>(rintEven(peakwindow * fs));
    const int minDelay = static_cast<int>(rintEven(mindelay * fs));

    std::vector<int> peaks;
    peaks.push_back(0);
    for (int w = 0; w < numWaves; ++w) {
        const int beg = begWaves[w];
        const int end = endWaves[w];
        if (end - beg < minLen) continue;
        // 取 [beg, end) 内的局部极大值中 prominence 最大者
        Vec seg(signal.begin() + beg, signal.begin() + end);
        const std::vector<int> loc = localMaxima1d(seg);
        if (loc.empty()) continue;
        int best = -1;
        double bestProm = -1e300;
        for (int idx : loc) {
            const double pr = prominenceOf(seg, idx);
            if (pr > bestProm) {
                bestProm = pr;
                best = idx;
            }
        }
        const int peak = beg + best;
        if (peak - peaks.back() > minDelay) peaks.push_back(peak);
    }
    if (!peaks.empty()) peaks.erase(peaks.begin());
    return peaks;
}

// --------------------------------- Charlton et al.（MSPTDfast v2）峰检测

/** 单窗口内的 MSPTD 峰检测，等价 _ppg_findpeaks_charlton 内部
 *  detect_peaks_and_onsets_using_msptd */
void msptdInWindow(const Vec& signal, double fs, const std::vector<double>& plausHrBpm,
                   bool useReducedScales, Vec& peaksOut, Vec& onsetsOut) {
    peaksOut.clear();
    onsetsOut.clear();
    const int N = static_cast<int>(signal.size());
    if (N < 8) return;
    const int L = static_cast<int>(std::ceil(N / 2.0) - 1);
    if (L < 1) return;

    const double plausHzLow = plausHrBpm[0] / 60.0;
    const double durnSignal = N / fs;
    int maxScale = L;
    int firstScaleToInclude = 0;
    if (useReducedScales) {
        std::vector<char> inc(L + 1, 0);
        for (int s = 1; s <= L; ++s) {
            const double scalesFs = (static_cast<double>(L) / s) / durnSignal;
            inc[s] = (scalesFs >= plausHzLow) ? 1 : 0;
        }
        int last = -1, first = -1;
        for (int s = 1; s <= L; ++s) {
            if (inc[s]) {
                if (first < 0) first = s;
                last = s;
            }
        }
        if (last < 0) return;  // 无有效尺度
        maxScale = last;       // 1-based -> 与 python "last index + 1" 等价（索引从 0 计）
        firstScaleToInclude = (first >= 1) ? (first - 1) : 0;
    }

    const Vec x = detrendLinear(signal);

    // 局部极大/极小尺度图
    std::vector<std::vector<char> > mMax(maxScale, std::vector<char>(N, 0));
    std::vector<std::vector<char> > mMin(maxScale, std::vector<char>(N, 0));
    for (int k = 1; k <= maxScale; ++k) {
        for (int i = k + 2; i <= N - k + 1; ++i) {
            if (x[i - 2] > x[i - k - 2] && x[i - 2] > x[i + k - 2]) mMax[k - 1][i - 2] = 1;
            if (x[i - 2] < x[i - k - 2] && x[i - 2] < x[i + k - 2]) mMin[k - 1][i - 2] = 1;
        }
    }

    // 选取局部极大值最多的尺度
    int lambdaMax = 0;
    long bestMax = -1;
    for (int k = 0; k < maxScale; ++k) {
        long s = 0;
        for (int i = 0; i < N; ++i) if (mMax[k][i]) ++s;
        if (s > bestMax) {
            bestMax = s;
            lambdaMax = k;
        }
    }
    int lambdaMin = 0;
    long bestMin = -1;
    for (int k = 0; k < maxScale; ++k) {
        long s = 0;
        for (int i = 0; i < N; ++i) if (mMin[k][i]) ++s;
        if (s > bestMin) {
            bestMin = s;
            lambdaMin = k;
        }
    }

    // 保留 [firstScaleToInclude, lambda] 行，取各列全为真的位置
    for (int i = 0; i < N; ++i) {
        bool all = true;
        for (int k = firstScaleToInclude; k <= lambdaMax && all; ++k) all = (mMax[k][i] != 0);
        if (all && lambdaMax >= firstScaleToInclude) peaksOut.push_back(i + 0.0);
    }
    for (int i = 0; i < N; ++i) {
        bool all = true;
        for (int k = firstScaleToInclude; k <= lambdaMin && all; ++k) all = (mMin[k][i] != 0);
        if (all && lambdaMin >= firstScaleToInclude) onsetsOut.push_back(i + 0.0);
    }
}

/** 等价 NeuroKit2 _ppg_findpeaks_charlton（win_durn=6，含 neurokit 的 tol_durn=0.15） */
std::vector<int> charltonPeaks(const Vec& signal, int fs) {
    std::vector<int> peaks;
    const int n = static_cast<int>(signal.size());
    if (n < 20 || fs <= 0) return peaks;

    const double winLen = 6.0;
    const double winOverlap = 0.2;
    const std::vector<double> plausHrBpm = {30.0, 200.0};
    double tolDurn = 0.15;  // neurokit 覆盖值
    const int dsFreq = 20;

    const double noSampsInWin = winLen * fs;
    std::vector<int> winStarts, winEnds;
    if (static_cast<double>(n) <= noSampsInWin) {
        winStarts.push_back(0);
        winEnds.push_back(n - 1);
    } else {
        const int winOffset = static_cast<int>(rintEven(noSampsInWin * (1 - winOverlap)));
        for (int s = 0; static_cast<double>(s) + noSampsInWin <= n; s += winOffset) {
            winStarts.push_back(s);
            winEnds.push_back(static_cast<int>(s + 1 + noSampsInWin));
        }
        if (!winEnds.empty() && winEnds.back() < n) {
            winStarts.push_back(static_cast<int>(n - 1 - noSampsInWin));
            winEnds.push_back(n);
        }
    }

    bool doDs = false;
    int dsFactor = 1;
    double dsFs = fs;
    if (fs > dsFreq) {
        doDs = true;
        dsFactor = static_cast<int>(std::floor(static_cast<double>(fs) / dsFreq));
        if (dsFactor < 1) dsFactor = 1;
        dsFs = fs / static_cast<double>(dsFactor);
    }

    std::vector<int> allPeaks;
    for (size_t w = 0; w < winStarts.size(); ++w) {
        const int ws = winStarts[w];
        const int we = winEnds[w];
        if (we - ws < 8) continue;
        Vec winSig(signal.begin() + ws, signal.begin() + we);

        Vec relSig;
        if (doDs) {
            for (int i = 0; i < static_cast<int>(winSig.size()); i += dsFactor) relSig.push_back(winSig[i]);
        } else {
            relSig = winSig;
        }
        const double relFs = doDs ? dsFs : static_cast<double>(fs);

        Vec p, t;
        msptdInWindow(relSig, relFs, plausHrBpm, true, p, t);

        if (doDs) {
            for (double& v : p) v *= dsFactor;
            for (double& v : t) v *= dsFactor;
        }

        double tolDur = tolDurn;
        if (relFs < 10) tolDur = 0.2;
        else if (relFs < 20) tolDur = 0.1;
        const int tol = static_cast<int>(std::ceil(relFs * tolDur));

        for (double& v : p) {
            const int pi = static_cast<int>(v);
            const int s = std::max(0, pi - tol);
            const int e = std::min(static_cast<int>(winSig.size()) - 1, pi + tol);
            if (e < s) continue;
            int best = s;
            for (int i = s; i <= e; ++i)
                if (winSig[i] > winSig[best]) best = i;
            v = static_cast<double>(best);
        }
        for (double v : p) allPeaks.push_back(ws + static_cast<int>(v));
    }

    std::sort(allPeaks.begin(), allPeaks.end());
    allPeaks.erase(std::unique(allPeaks.begin(), allPeaks.end()), allPeaks.end());
    return allPeaks;
}

// --------------------------------------------------- 清洗（ppg_clean elgendi）

Vec cleanElgendi(const Vec& raw, const Params& p) {
    const std::vector<Biquad> sos = designButterBandpass(p.filterOrder, p.bandLowHz, p.bandHighHz,
                                                          static_cast<double>(p.samplingRate));
    if (p.zeroPhaseFilter) return sosFiltFilt(sos, raw, p.filterPadLen);
    return sosFilt(sos, raw);
}

// ------------------------------------------------------------ templatematch

/** Pearson 相关系数（numpy.corrcoef 等价） */
double pearson(const Vec& a, const Vec& b) {
    const size_t n = a.size();
    if (n < 2 || b.size() != n) return std::numeric_limits<double>::quiet_NaN();
    double sa = 0, sb = 0;
    for (size_t i = 0; i < n; ++i) {
        sa += a[i];
        sb += b[i];
    }
    const double ma = sa / n, mb = sb / n;
    double num = 0, da = 0, db = 0;
    for (size_t i = 0; i < n; ++i) {
        const double ua = a[i] - ma, ub = b[i] - mb;
        num += ua * ub;
        da += ua * ua;
        db += ub * ub;
    }
    if (da <= 0.0 || db <= 0.0) return std::numeric_limits<double>::quiet_NaN();
    return num / std::sqrt(da * db);
}

/** 逐拍模板匹配质量（等价 nk.ppg_quality templatematch）
 *  @param peaks 峰位置（样本索引）
 *  @return 逐点质量（0~1），长度 = signal.size()；无法计算时为空 */
Vec templatematchQuality(const Vec& signal, const std::vector<int>& peaks, int fs, int minPeaks) {
    const int n = static_cast<int>(signal.size());
    Vec quality;
    if (peaks.size() < static_cast<size_t>(minPeaks)) return quality;   // nk.signal_period 需 >3 个峰

    // 平均周期（近似 nk.signal_rate 在 desired_length 上插值后的均值）
    double wsum = 0.0, wperiod = 0.0;
    double sumPeriod = 0.0;
    for (size_t i = 1; i < peaks.size(); ++i) sumPeriod += (peaks[i] - peaks[i - 1]) / double(fs);
    const size_t nP = peaks.size();
    Vec period(nP, 0.0);
    period[0] = sumPeriod / double(nP - 1);
    for (size_t i = 1; i < nP; ++i) period[i] = (peaks[i] - peaks[i - 1]) / double(fs);
    // 以时间跨度为权重的加权平均（与插值后求均值的差异可忽略）
    for (size_t i = 0; i < nP; ++i) {
        double wgt;
        if (i == 0) wgt = static_cast<double>(peaks[0]);
        else wgt = static_cast<double>(peaks[i] - peaks[i - 1]);
        if (i == nP - 1) wgt += static_cast<double>(n - 1 - peaks[nP - 1]);
        wsum += wgt;
        wperiod += wgt * period[i];
    }
    const double meanPeriodSec = (wsum > 0) ? (wperiod / wsum) : 0.0;
    if (!(meanPeriodSec > 0.0)) return quality;

    // 单周期窗口 = 平均周期（nk: window_size = 60/mean_rate）
    const int startOff = static_cast<int>(-0.5 * meanPeriodSec * fs);  // 截断（向零），同 python int()
    const int endOff = static_cast<int>(0.5 * meanPeriodSec * fs);
    const int lenCycle = endOff - startOff;
    if (lenCycle < 3) return quality;

    // 提取各周期形态（越界周期 -> NaN -> 丢弃，同 nk 的边界 NaN 缓冲）
    Vec templateWave(lenCycle, 0.0);
    std::vector<int> validPeaks;
    std::vector<Vec> cycles;
    for (size_t i = 0; i < peaks.size(); ++i) {
        const int s = peaks[i] + startOff;
        const int e = peaks[i] + endOff;  // 开区间
        if (s < 0 || e > n) continue;     // 含越界 -> 该周期作废
        Vec cyc(lenCycle, 0.0);
        for (int j = 0; j < lenCycle; ++j) cyc[j] = signal[s + j];
        cycles.push_back(cyc);
        validPeaks.push_back(peaks[i]);
    }
    if (cycles.size() < 2) return quality;

    for (int t = 0; t < lenCycle; ++t) {
        double s = 0.0;
        for (size_t c = 0; c < cycles.size(); ++c) s += cycles[c][t];
        templateWave[t] = s / static_cast<double>(cycles.size());
    }

    // 逐拍与模板的相关系数
    const size_t nCc = cycles.size() - 1;  // 末拍不参与（同 nk）
    Vec cc(nCc, 0.0);
    for (size_t c = 0; c < nCc; ++c)
        cc[c] = pearson(cycles[c], templateWave);

    // 逐点插值（method="previous"）：峰之前的样本沿用上一拍的相关系数
    quality.assign(n, 0.0);
    for (size_t c = 0; c < nCc; ++c) {
        const int from = validPeaks[c];
        const int to = (c + 1 < nCc) ? validPeaks[c + 1] : n;
        const double val = std::isfinite(cc[c]) ? cc[c] : 0.0;
        for (int i = std::max(0, from); i < std::min(to, n); ++i) quality[i] = val;
    }
    // 首峰之前沿用第一个相关系数（scipy interp1d 'previous' 外插行为）
    const int firstPeak = validPeaks.empty() ? 0 : validPeaks[0];
    for (int i = 0; i < std::min(firstPeak, n); ++i)
        quality[i] = std::isfinite(cc[0]) ? cc[0] : 0.0;
    return quality;
}

// ------------------------------------------------------------------ ICI

/** 等价 nk.ppg_quality(method="ho2025") / _quality_ici + _filter_close_cycles */
Vec iciQuality(const Vec& signal, const std::vector<int>& primary, const std::vector<int>& secondary,
               int fs, double tolMs) {
    const int n = static_cast<int>(signal.size());
    Vec quality(n, 0.0);
    const int tol = static_cast<int>((tolMs / 1000.0) * fs);
    if (primary.size() < 2) return quality;

    // 过滤过近的峰，保留幅值更高者
    std::vector<int> p1, p2;
    if (!primary.empty()) {
        p1.push_back(primary[0]);
        for (size_t i = 1; i < primary.size(); ++i) {
            if (primary[i] - p1.back() > tol) p1.push_back(primary[i]);
            else if (signal[primary[i]] > signal[p1.back()]) p1.back() = primary[i];
        }
    }
    if (!secondary.empty()) {
        p2.push_back(secondary[0]);
        for (size_t i = 1; i < secondary.size(); ++i) {
            if (secondary[i] - p2.back() > tol) p2.push_back(secondary[i]);
            else if (signal[secondary[i]] > signal[p2.back()]) p2.back() = secondary[i];
        }
    }
    if (p1.size() < 2) return quality;

    for (size_t i = 0; i + 1 < p1.size(); ++i) {
        const int start = p1[i], end = p1[i + 1];
        bool matchStart = false, matchEnd = false, within = false;
        for (int s : p2) {
            if (std::abs(start - s) <= tol) matchStart = true;
            if (std::abs(end - s) <= tol) matchEnd = true;
            if ((start + tol) < s && s < (end - tol)) within = true;
        }
        if (matchStart && matchEnd && !within) {
            for (int k = start; k < std::min(end, n); ++k) quality[k] = 1.0;
            if (i == 0) for (int k = 0; k < std::min(start, n); ++k) quality[k] = 1.0;
            if (i + 2 == p1.size()) for (int k = std::max(0, end); k < n; ++k) quality[k] = 1.0;
        }
    }
    return quality;
}

}  // namespace

// ------------------------------------------------------------------ 公开接口

QualityLevel classify(double score) {
    if (score < 60.0) return QualityLevel::Poor;
    if (score < 80.0) return QualityLevel::Acceptable;
    return QualityLevel::Good;
}

const char* levelName(QualityLevel level) {
    switch (level) {
        case QualityLevel::Poor: return "poor";
        case QualityLevel::Acceptable: return "acceptable";
        default: return "good";
    }
}

double minRequiredSeconds() { return static_cast<double>(kMinAssessSeconds); }

int minRequiredSamples(int samplingRate) {
    return (samplingRate > 0) ? samplingRate * kMinAssessSeconds : 0;
}

double recommendedSeconds(double heartRateBpm) {
    // 双指标同时有效所需长度 ≈ 320 / 心率(bpm)，约 5.3 个心动周期；下限 4 s
    if (!(heartRateBpm > 0.0)) return 10.0;
    const double need = 320.0 / heartRateBpm;
    return (need < static_cast<double>(kMinAssessSeconds)) ? static_cast<double>(kMinAssessSeconds) : need;
}

std::vector<double> clean(const std::vector<double>& ppg, const Params& params) {
    return cleanElgendi(ppg, params);
}

std::vector<int> detectPeaks(const std::vector<double>& cleanedPpg, const Params& params,
                             const std::string& method) {
    std::string m = method;
    for (size_t i = 0; i < m.size(); ++i) m[i] = static_cast<char>(std::tolower(m[i]));
    if (m == "charlton" || m == "msptd") return charltonPeaks(cleanedPpg, params.samplingRate);
    return elgendiPeaks(cleanedPpg, params.samplingRate);
}

Assessor::Assessor(const Params& params) : params_(params) {
    if (params_.samplingRate <= 0) throw std::invalid_argument("samplingRate must be > 0");
    if (params_.weightTemplate + params_.weightIci <= 0) throw std::invalid_argument("weights must be > 0");
}

Result Assessor::assess(const std::vector<float>& ppg) const {
    return assess(Vec(ppg.begin(), ppg.end()));
}

Result Assessor::assess(const Vec& ppg) const {
    Result r;
    r.nSamples = static_cast<int>(ppg.size());
    r.fs = params_.samplingRate;
    const int n = r.nSamples;
    r.qualityTemplate.assign(n, 0.0f);
    r.qualityIci.assign(n, 0.0f);
    r.score.assign(n, 0.0f);

    if (n < params_.samplingRate * kMinAssessSeconds) {   // nk.signal_cyclesegment 要求 >= 4 s
        r.status = "too_short";
        return r;
    }

    // 1) 清洗
    const Vec cleaned = cleanElgendi(ppg, params_);

    // 2) 峰检测：主 = charlton(MSPTDfastv2)，次 = elgendi
    const std::vector<int> peaksElg = elgendiPeaks(cleaned, params_.samplingRate);
    const std::vector<int> peaksChar = charltonPeaks(cleaned, params_.samplingRate);
    r.nPeaksElgendi = static_cast<int>(peaksElg.size());
    r.nPeaksCharlton = static_cast<int>(peaksChar.size());
    r.peaksElgendi = peaksElg;
    r.peaksCharlton = peaksChar;

    // 3) templatematch（需 >3 个峰）
    const Vec qT = templatematchQuality(cleaned, peaksElg, params_.samplingRate, params_.minPeaks);
    // 4) ICI
    const Vec qI = iciQuality(cleaned, peaksChar, peaksElg, params_.samplingRate, params_.iciTolMs);

    const bool hasT = !qT.empty();
    const bool hasI = !qI.empty();
    if (!hasT && !hasI) {
        r.status = "too_few_peaks";
        return r;
    }

    // 心率（基于次检测器，与 templatematch 的平均周期一致）
    if (peaksElg.size() > 1) {
        double sum = 0;
        for (size_t i = 1; i < peaksElg.size(); ++i) sum += (peaksElg[i] - peaksElg[i - 1]) / double(params_.samplingRate);
        const double p = sum / double(peaksElg.size() - 1);
        r.heartRateBpm = (p > 0) ? 60.0 / p : 0.0;
    }

    // 5) 分量平滑 + 加权合成 0~100
    const Vec qTs = hasT ? smoothIgnoreNaN(qT, params_.samplingRate, params_.smoothWindowSec) : Vec();
    const Vec qIs = hasI ? smoothIgnoreNaN(qI, params_.samplingRate, params_.smoothWindowSec) : Vec();

    double wT = hasT ? params_.weightTemplate : 0.0;
    double wI = hasI ? params_.weightIci : 0.0;
    if (hasT && hasI) {
        // 两分量均可用：按配置权重合成
    } else if (hasT) {
        wI = 0.0;
    } else {
        // 峰数不足导致 templatematch 不可用：权重全部让给 ICI，
        // 此时 score 等价于 100×ICI，可能出现虚高。使用端需检查 scoreTemplate 是否为 0。
        wT = 0.0;
    }
    const double wSum = wT + wI;
    double sumT = 0.0, sumI = 0.0, sumS = 0.0;
    for (int i = 0; i < n; ++i) {
        // 分量按原始定义输出（逐拍 CC / 0-1），仅综合分使用平滑值
        const double tRaw = hasT ? qT[i] : 0.0;
        const double cRaw = hasI ? qI[i] : 0.0;
        const double t = hasT ? qTs[i] : 0.0;
        const double c = hasI ? qIs[i] : 0.0;
        const double s = (wSum > 0) ? (wT * t + wI * c) / wSum : 0.0;
        r.qualityTemplate[i] = static_cast<float>(tRaw);
        r.qualityIci[i] = static_cast<float>(cRaw);
        r.score[i] = static_cast<float>(s * 100.0);
        sumT += tRaw;
        sumI += cRaw;
        sumS += s;
    }
    const double dn = static_cast<double>(n);
    r.scoreTemplate = sumT / dn;
    r.scoreIci = sumI / dn;
    r.scoreMean = (sumS / dn) * 100.0;
    r.status = "ok";
    return r;
}

bool Assessor::assessWindow(const std::vector<double>& ppg, double& score) const {
    const Result r = assess(ppg);
    score = r.scoreMean;
    return r.status == "ok";
}

// ------------------------------------------------------------ 便捷参数设置

void Assessor::setSampleRate(int fs) {
    if (fs > 0) params_.samplingRate = fs;
}

void Assessor::setSmoothWindow(double sec) {
    params_.smoothWindowSec = (sec > 0.0) ? sec : 0.0;
}

void Assessor::setWeights(double wTemplate, double wIci) {
    if (wTemplate + wIci <= 0.0) throw std::invalid_argument("weights must be > 0");
    params_.weightTemplate = wTemplate;
    params_.weightIci = wIci;
}

void Assessor::setCausalFilter(bool enable) {
    params_.zeroPhaseFilter = !enable;
}

void Assessor::setParams(const Params& p) {
    if (p.samplingRate <= 0) throw std::invalid_argument("samplingRate must be > 0");
    if (p.weightTemplate + p.weightIci <= 0) throw std::invalid_argument("weights must be > 0");
    params_ = p;
}

}  // namespace ppgsigquality
