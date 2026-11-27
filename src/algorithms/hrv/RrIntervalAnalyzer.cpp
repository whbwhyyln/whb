#include "xyshare/algorithms/hrv/RrIntervalAnalyzer.h"

#include <algorithm>
#include <cstdint>
#include <limits>

namespace {

// 原算法的 ResampleRR 每隔 250 个采样点取一个值。在 500 Hz 下为 2 Hz。
constexpr std::int64_t kResampleStep = 250;

// 直接计算旧算法 fit_rr + ResampleRR 在各取样点的值，不生成稀疏 RR 数组
// 和逐采样点的 rr_fit_buf。峰位置仍按原 ComputeHRV_RR 的整数截断规则计算。
std::vector<double> ResampleFromRR(const std::vector<int>& rawRR,
                                   const std::vector<int>& cleanRR,
                                   int sampleRate)
{
    std::vector<double> result;
    if (rawRR.empty() || rawRR.size() != cleanRR.size() || sampleRate <= 0)
        return result;

    std::vector<std::int64_t> peakPositions;
    peakPositions.reserve(rawRR.size());
    std::int64_t elapsedMs = 0;
    for (int value : rawRR) {
        if (value <= 0 || elapsedMs > (std::numeric_limits<std::int64_t>::max() - value))
            return {};
        elapsedMs += value;
        // 避免 elapsedMs * sampleRate 溢出。
        if (elapsedMs > std::numeric_limits<std::int64_t>::max() / sampleRate)
            return {};
        peakPositions.push_back(elapsedMs * sampleRate / 1000);
    }

    // 极短 RR 可能落在同一采样点；旧稀疏数组会让后值覆盖前值。
    // 将相同位置合并，既保持该行为，也避免插值时分母为零。
    std::vector<std::int64_t> positions;
    std::vector<int> values;
    positions.reserve(peakPositions.size());
    values.reserve(cleanRR.size());
    for (size_t i = 0; i < peakPositions.size(); ++i) {
        if (!positions.empty() && positions.back() == peakPositions[i])
            values.back() = cleanRR[i];
        else {
            positions.push_back(peakPositions[i]);
            values.push_back(cleanRR[i]);
        }
    }

    // 与旧算法一致：首峰之前使用首个 RR，峰间线性插值。
    // 旧代码在最后一个峰后补最后一个 RR；这里仍保留该边界处理。
    size_t right = 0;
    for (std::int64_t sample = 0; sample <= peakPositions.back(); sample += kResampleStep) {
        while (right < positions.size() && positions[right] <= sample) ++right;
        if (right == 0)
            result.push_back(values.front());
        else if (right == positions.size())
            result.push_back(values.back());
        else {
            const size_t left = right - 1;
            const double fraction = static_cast<double>(sample - positions[left]) /
                                    static_cast<double>(positions[right] - positions[left]);
            result.push_back(values[left] + (values[right] - values[left]) * fraction);
        }
        if (sample > std::numeric_limits<std::int64_t>::max() - kResampleStep) break;
    }
    return result;
}

} // namespace

ComputeHRVCompact::ComputeHRVCompact(int sampleRate)
    : sampleRate_(sampleRate)
{
}

void ComputeHRVCompact::SetUserInfo(int age, int sex)
{
    age_ = age;
    sex_ = sex;
}

HRVIndex ComputeHRVCompact::Compute(const std::vector<int>& rrMs)
{
    if (sampleRate_ <= 0 || rrMs.size() < 4 ||
        std::any_of(rrMs.begin(), rrMs.end(), [](int value) { return value <= 0; }))
        return HRVIndex{};

    // 每次使用新实例，避免短输入沿用上一次的频谱或评分。
    ComputeHRV engine(sampleRate_);
    engine.SetUserInfo(age_, sex_);
    engine.SetAgeScoringWeight(ageScoringWeight_);
    engine.PreProRR(rrMs);
    engine.Cal_HRV_RRInterval();
    engine.Compute_TimeIndex();

    engine.Resample_rr_buf = ResampleFromRR(rrMs, engine.rrInterval, sampleRate_);
    if (engine.Resample_rr_buf.size() < 4) return engine.getResult();
    engine.PreprocessResampleRR();
    engine.Compute_FFTSpectrum();
    engine.Compute_FrequecyIndex();
    engine.Cal_MPIndex();
    engine.ComputeNonLinearIndex();
    return engine.getResult();
}
