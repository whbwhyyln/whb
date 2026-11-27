#include "xyshare/algorithms/hrv/HrvResultMapping.h"
#pragma once
#include "xyshare/algorithms/ppg/DevicePpgApi.h"
#include "xyshare/algorithms/ppg/PPGPulsePro.h"
#include "xyshare/algorithms/hrv/RrIntervalAnalyzer.h"
#include <algorithm>
#include <cmath>
namespace ppg {
// 与科研手环同源：最近660个相邻 on 起点间期，使用原有紧凑RR预处理和HRV计算。
inline int writePulseHrv(PPGPulsePro* analyzer, int age, int sex, PPG_HRV_RESULT* out,
    int* rr, int rrCapacity, double* frequency, double* power, int spectrumCapacity,
    int* histogramX, int* histogramY, int histogramCapacity)
{
    if (!analyzer || !out || out->structSize != sizeof(PPG_HRV_RESULT)
        || !rr || !frequency || !power || !histogramX || !histogramY
        || histogramCapacity < 1 || histogramCapacity > 2000 || age < 1 || age > 120 || (sex != 0 && sex != 1)) return 0;
    auto intervals = analyzer->rrMilliseconds();
    if (intervals.size() > 660) intervals.erase(intervals.begin(), intervals.end()-660);
    if (intervals.size() < 4) return 0;
    ComputeHRVCompact engine(analyzer->sampleRate()); engine.SetUserInfo(age, sex);
    const HRVIndex hrvIndex = engine.Compute(intervals);
    const int rrCount = static_cast<int>(hrvIndex.rr.size());
    const int spectrumCount = static_cast<int>(std::min(hrvIndex.freq.freq.size(), hrvIndex.freq.psd.size()));
    if (!std::isfinite(hrvIndex.time.RR_mean) || hrvIndex.time.RR_mean <= 0) return 0;
    if (rrCapacity < rrCount || spectrumCapacity < spectrumCount) return -std::max(rrCount, spectrumCount);
    out->rrCount = rrCount; out->spectrumCount = spectrumCount; out->histogramCount = histogramCapacity;
    xyshare::mapHrv(hrvIndex,*out);
    std::copy(hrvIndex.rr.begin(), hrvIndex.rr.end(), rr);
    std::copy_n(hrvIndex.freq.freq.begin(), spectrumCount, frequency);
    std::copy_n(hrvIndex.freq.psd.begin(), spectrumCount, power);
    const int width = 2000 / histogramCapacity;
    for (int i = 0; i < histogramCapacity; ++i) {
        histogramX[i] = i * width;
        histogramY[i] = 0;
    }
    for (int value : hrvIndex.rr) {
        if (value >= 0) ++histogramY[std::min(value / width, histogramCapacity - 1)];
    }
    return 1;
}
// 所有设备的公开HRV查询从所属分析器读取已保存资料。
inline int writePulseHrv(PPGPulsePro* analyzer, PPG_HRV_RESULT* out,
    int* rr, int rrCapacity, double* frequency, double* power, int spectrumCapacity,
    int* histogramX, int* histogramY, int histogramCapacity)
{
    return analyzer ? writePulseHrv(analyzer, analyzer->userAge(), analyzer->userSex(), out,
        rr, rrCapacity, frequency, power, spectrumCapacity, histogramX, histogramY, histogramCapacity) : 0;
}
inline int writeApgIndices(PPGPulsePro* analyzer, double* res)
{
    if (!res) return 0;
    std::fill_n(res,14,0.0);
    return analyzer ? analyzer->getBestPpgApgIndices(res) : 0;
}

}
