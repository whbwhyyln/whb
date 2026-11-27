#pragma once
#include "xyshare/algorithms/hrv/HrvStatisticsKernel.h"

// ComputeHRV 保留原有调用入口；各模块只负责一个计算阶段。
// h 是同一次计算的工作区，调用顺序仍由 ComputeHRV / ComputeHRVCompact 控制。
// 异常 RR 清理、稀疏序列提取、插值和频谱输入准备。
class HrvPreprocessing {
public:
    static void PreProRR(ComputeHRV& h, std::vector<int> p_data_buf);
    static void PreProRRforfftSpectrum(ComputeHRV& h);
    static void fit_rr(ComputeHRV& h);
    static void ResampleRR(ComputeHRV& h);
    static void PreprocessResampleRR(ComputeHRV& h);
    static void Cal_HRV_RRInterval(ComputeHRV& h);
    static void Cal_HistogramData(ComputeHRV& h, int* HistogramXData, int* HistogramYData, int IntervalNum);
};

// 时域统计量和直方图派生的 Psi / ApEn。
class HrvTimeDomain {
public:
    static void Compute_TimeIndex(ComputeHRV& h);
    static double Cacul_Psi(ComputeHRV& h, const std::vector<int>& rr_buf, int rr_len);
    static double Cacul_Apen(ComputeHRV& h, int rr_len,  const std::vector<int>& rr_buf);
};

// FFT 功率谱及 VLF / LF / HF 频带积分。
class HrvFrequencyDomain {
public:
    static void Compute_FrequecyIndex(ComputeHRV& h);
    static int cal_fft_len(ComputeHRV& h, int len);
    static void Compute_FFTSpectrum(ComputeHRV& h);
};

// 基于年龄、性别常模的压力及自主神经评分。
class HrvMentalPressure {
public:
    static double Cal_TpScore(ComputeHRV& h, double tp, int age, int gender);
    static double Cal_MsiScore(ComputeHRV& h, double ratio, int age, int gender);
    static double CalSdnnScore(ComputeHRV& h, double sdnn, int age, int gender);
    static double CalPsiScore(ComputeHRV& h, double psi, int age, int gender);
    static double CalLfScore(ComputeHRV& h, double lf, int age, int gender);
    static double CalHfScore(ComputeHRV& h, double hf, int age, int gender);
    static double CalHrtstate(ComputeHRV& h, double mean_hrt, int age, int gender);
    static double Cal_TotolScore(ComputeHRV& h, double psiscore, double sdnnscore, double msiscore);
    static double Cal_ANSBalance(ComputeHRV& h, double lfnorm, int age, int gender);
    static double Cacul_Emotion(ComputeHRV& h, double lfhf);
    static void Cal_MPIndex(ComputeHRV& h);
};

// 相邻 RR 的 Poincaré 投影与向量指标。
class HrvNonlinear {
public:
    static void ComputeNonLinearIndex(ComputeHRV& h);
};
