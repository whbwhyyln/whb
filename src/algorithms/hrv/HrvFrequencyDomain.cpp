#include "HrvComputeModules.h"
#include "xyshare/algorithms/hrv/HRVParamTable.h"
#include "xyshare/algorithms/spectral/FFTAlg.h"
#include "xyshare/core/numeric/VectorPro.h"
#include <algorithm>
#include <cmath>
#include <vector>

// HrvFrequencyDomain: preserve the original arithmetic and iteration order for result parity.

void HrvFrequencyDomain::Compute_FrequecyIndex(ComputeHRV& h)
{
    auto& hrvIndex = h.hrvIndex;

    int fft_len = hrvIndex.freq.fft_len;

    // 频段分界频率（Hz），与原实现阈值完全一致
    constexpr double VLF_LOW  = 0.001;  // VLF 下界
    constexpr double VLF_HIGH = 0.04;   // VLF/LF 分界
    constexpr double LF_HIGH  = 0.15;   // LF/HF 分界
    constexpr double HF_HIGH  = 0.4;    // HF 上界

    double VLF = 0;
    double LF = 0;
    double HF = 0;
    for (int i = 0; i < fft_len; i++)
    {
        if (hrvIndex.freq.freq[i] >= VLF_LOW && hrvIndex.freq.freq[i] < VLF_HIGH)
            VLF += hrvIndex.freq.psd[i];
        if (hrvIndex.freq.freq[i] >= VLF_HIGH && hrvIndex.freq.freq[i] < LF_HIGH)
            LF += hrvIndex.freq.psd[i];
        if (hrvIndex.freq.freq[i] >= LF_HIGH && hrvIndex.freq.freq[i] < HF_HIGH)
            HF += hrvIndex.freq.psd[i];
    }
    double TP = VLF + LF + HF;
    double LFNorm = LF * 100 / (LF + HF);
    double HFNorm = HF * 100 / (LF + HF);
    double LFHFRatio = LF / HF;
    hrvIndex.freq.VLF = VLF;
    hrvIndex.freq.LF = LF;
    hrvIndex.freq.HF = HF;
    hrvIndex.freq.TP = TP;
    hrvIndex.freq.LFnorm = LFNorm;
    hrvIndex.freq.HFnorm = HFNorm;
    hrvIndex.freq.LFHF = LFHFRatio;
}

int HrvFrequencyDomain::cal_fft_len(ComputeHRV& h, int len)
{

    // 返回不大于 len 的最大 2 次幂（FFT 点数需为 2 的幂）
    int result = 1;
    while (result * 2 <= len)
        result *= 2;
    return result;
}

void HrvFrequencyDomain::Compute_FFTSpectrum(ComputeHRV& h)
{
    auto& p_data_buf_prepro_freq = h.p_data_buf_prepro_freq;
    auto& hrvIndex = h.hrvIndex;

    int data_len = p_data_buf_prepro_freq.size();
    int fft_len = h.cal_fft_len(data_len);

    const double PI = 3.1415926535897932384626433832795028841971;
    const double windowPhase = 2 * PI / fft_len;   // Hann 窗相移步长

    // 加 Hann 窗并累加窗口能量平方和（用于后续归一化）
    std::vector<double> windowedData(fft_len);
    double window_sum = 0.0;
    for (int i = 0; i < fft_len; ++i) {
        double window = (1.0 - cos(i * windowPhase)) * 0.5;
        windowedData[i] = p_data_buf_prepro_freq[i] * window;
        window_sum += window * window;
    }
    double normalization_factor = window_sum / fft_len;

    std::vector<double> freq(fft_len);
    std::vector<double> psd(fft_len);
    FFT2(windowedData.data(), freq.data(), psd.data(), fft_len, 2);

    // 功率谱按窗口能量归一化
    for (int i = 0; i < fft_len; i++)
        psd[i] = psd[i] / normalization_factor;

    // 仅保留单边谱前半段
    hrvIndex.freq.fft_len = fft_len / 2;
    hrvIndex.freq.freq.clear();
    hrvIndex.freq.psd.clear();
    hrvIndex.freq.freq.reserve(fft_len / 2);
    hrvIndex.freq.psd.reserve(fft_len / 2);
    for (int i = 0; i < fft_len / 2; i++)
    {
        hrvIndex.freq.freq.push_back(freq[i]);
        hrvIndex.freq.psd.push_back(psd[i]);
    }
}
