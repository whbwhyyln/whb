#pragma once
#include <algorithm>
#include <cmath>

// APG 附加指标的确定性换算。仅使用同一代表心搏的 a-e 幅值，不滤波、不选窗。
// res[0..6]为状态权重，[7]分类，[8]估算年龄，[9..12]DPI/SP/BVT/RBV，[13]K。
namespace ppg {
inline bool computeApgIndices(const double* amplitudes, double k, int age, double* res)
{
    if (!res) return false;
    std::fill_n(res, 14, 0.0);
    if (!amplitudes || !std::isfinite(k)) return false;
    for (int i = 0; i < 5; ++i) if (!std::isfinite(amplitudes[i])) return false;
    const double a = amplitudes[0], b = amplitudes[1], c = amplitudes[2], d = amplitudes[3];
    if (std::fabs(a) <= 1e-12 || std::fabs(d) <= 1e-12) return false;
    const double ratio = std::fabs(b / d);
    const double dpi = (b - c - d) / a * 100.0, sp = b / a * 100.0;
    const double bvt = c / a * 100.0, rbv = d / a * 100.0;
    if (!std::isfinite(ratio) || !std::isfinite(dpi) || !std::isfinite(sp) ||
        !std::isfinite(bvt) || !std::isfinite(rbv)) return false;

    // 沿用既有 |b/d| 分类与权重映射；仅省去重复的波形处理和随机修正。
    int state = 0, ageOffset = -3;
    if (ratio > 4.0) res[0] = 1.0;
    else if (ratio > 3.0) {
        res[0] = 0.6 * ratio - 1.6; res[1] = 1.0 - res[0]; state = 1; ageOffset = -2;
    } else if (ratio > 2.0) {
        res[1] = 0.5 * ratio - 0.5; res[2] = 1.0 - res[1]; state = 1; ageOffset = -1;
    } else if (ratio > 1.5) {
        res[2] = 0.5 * ratio; res[3] = 1.0 - res[2]; state = 2; ageOffset = 0;
    } else if (ratio > 1.0) {
        res[2] = 0.3 * ratio; res[3] = 1.0 - res[2]; state = 2; ageOffset = 1;
    } else if (ratio > 0.5) {
        res[3] = 0.5 * ratio; res[4] = 0.35 * ratio; res[5] = 1.0 - 0.85 * ratio;
        state = 3; ageOffset = 2;
    } else if (ratio > 0.3) {
        res[4] = 0.15 * ratio; res[5] = 0.65 * ratio; res[6] = 1.0 - 0.8 * ratio;
        state = 4; ageOffset = 3;
    } else {
        res[5] = 0.5 * ratio; res[6] = 1.0 - res[5]; state = 5; ageOffset = 4;
    }
    res[7] = state;
    res[8] = std::max(0.0, static_cast<double>(age) + ageOffset);
    const auto limit = [](double value, double low, double high) {
        return std::max(low, std::min(value, high));
    };
    res[9] = limit(dpi, -150.0, 0.0); res[10] = limit(sp, -150.0, 0.0);
    // c/a is signed: positive c waves are meaningful. Clamping BVT to zero
    // erased all positive results (including the range shown in APG manuals).
    res[11] = bvt; res[12] = limit(rbv, -50.0, 0.0);
    res[13] = k;
    return true;
}
}
