#pragma once

#include "xyshare/algorithms/ppg/PulseMorphology.h"
#include <vector>
#include <array>

// 可供任意 PPG 设备复用的单通道分析器。输入波形的极性由调用方统一处理。
class PPGPulsePro {
public:
    explicit PPGPulsePro(int sampleRate, int featureIntervalSeconds = 5);
    // 改变采样率会清空当前分析历史；无效采样率返回 false 且不改变状态。
    bool setSampleRate(int sampleRate);
    // 特征提取间隔（秒）可在采集中修改；质量评分始终每秒更新。
    bool setFeatureIntervalSeconds(int seconds);
    void reset();
    // valid=false 表示脱落/断流：保留历史输出，以 NaN 标记该点并重新开始 10 秒窗口。
    void input(double sample, bool valid = true);

    int sampleRate() const { return sample_rate_; }
    int featureIntervalSeconds() const { return feature_interval_seconds_; }
    float quality() const { return latest_quality_; } // 最近 10 秒，每秒更新；不足时为 -1。
    float bestQuality() const { return best_quality_; }
    bool setUserInfo(int age, int sex) {
        if (age<1 || age>120 || (sex!=0 && sex!=1)) return false;
        user_age_=age; user_sex_=sex; return true;
    }
    int userAge() const { return user_age_; }
    int userSex() const { return user_sex_; } // -1: 尚未设置有效资料。
    void setUserAge(int age) { if (age > 0 && age <= 120) user_age_ = age; }
    const ppg::AnalysisResult* latestAnalysis() const;
    const ppg::AnalysisResult* bestAnalysis() const;
    // 每个真实连续段统一滤波并提取特征，不拼接独立滑窗；缺失样点保留NaN。
    const std::vector<double>& processedWave();
    // 仅重算全程输出及对应特征，不改变实时RR/HRV、质量评分和最佳10秒指标。
    bool setProcessedFilter(int bandpassEnabled, double lowHz, double highHz,
        int order, double stopbandDb, int smoothingEnabled, int windowMs);
    // 与全程波形对应的五个PPG特征点；位置为全程绝对下标，缺失为-1。
    // 每行一个去重心搏，容量为心搏数；不足返回负所需行数且不写任何数组。
    int getProcessedFiducials(int* on, int* sp, int* dn, int* dp, int* off, int capacity);
    const std::vector<int>& onsets() const { return onsets_; } // 全程绝对采样点下标。
    const std::vector<int>& peaks() const { return peaks_; }
    const std::vector<float>& onsetValues() const { return onset_values_; }
    const std::vector<float>& peakValues() const { return peak_values_; }
    std::vector<int> rrMilliseconds() const; // 从同一连续段的相邻有效 on 起点计算；无效间期跳过。

    // 所有设备共用的容量安全输出。容量不足返回 -所需数量，不写输出；无结果返回0。
    int getAnalyzedWave(double* ppgWave, double* vpgWave, double* apgWave, int capacity) const;
    int getAnalyzedFiducials(int* onset, int* peak, int* notch, int capacity) const;
    int getAnalyzedExtendedFiducials(int* dp, int* off, int* u, int* v, int* w,
        int* a, int* b, int* c, int* d, int* e, int* f, int capacity) const;
    int getBestPpgSingleBeat(double* ppgWave, double* vpgWave, double* apgWave,
        int capacity, int* fiducials, float* quality) const;
    int getBestPpgStatistics(double* mean, double* median, double* stddev, double* p25,
        double* p75, double* iqr, double* skew, double* kurtosis, double* mad,
        int capacity, float* quality) const;
    int getBestPpgStatisticName(int index, char* name, int capacity) const;
    // 保留既有 p,a,v 参数顺序，输出完整最佳10秒窗口及同一代表心搏的附加指标。
    // 仅计算同一代表心搏的14项APG指标；不复制波形，成功1、失败0。
    int getBestPpgApgIndices(double* res) const;
    void getAPPGIndex_New(double* p, double* a, double* v, int* feats,
        double* amps, double* res, int age = -1) const;

private:
    void analyzeFeatures();
    void analyzeQuality();
    std::vector<double> windowSnapshot() const; // 仅分析时线性化环形窗，不在每个输入点搬移10秒数据。
    void appendProcessedFiducials(const ppg::AnalysisResult& analysis, long long start,
        std::vector<std::array<int,5>>& output) const;
    int sample_rate_;
    bool processed_bandpass_ = true, processed_smoothing_ = true;
    double processed_low_hz_ = 0.5000001, processed_high_hz_ = 12, processed_stopband_db_ = 20;
    int processed_order_ = 4, processed_window_ms_ = 50;
    int user_age_ = 18;
    int user_sex_ = -1;
    int feature_interval_seconds_;
    long long total_samples_ = 0;
    long long segment_samples_ = 0;
    long long last_peak_ = -1;
    float latest_quality_ = -1.0f;
    float best_quality_ = -1.0f;
    bool has_latest_ = false;
    bool processed_dirty_ = false;
    mutable bool best_analysis_ready_ = false;
    std::vector<double> window_;
    size_t window_head_ = 0;
    std::vector<double> processed_wave_;
    std::vector<double> raw_wave_; // 全程原始输入；与窗口分析缓存分离，避免拼接滤波接缝。
    std::vector<double> best_window_;
    ppg::AnalysisResult latest_analysis_;
    mutable ppg::AnalysisResult best_analysis_;
    std::vector<int> onsets_;
    std::vector<int> peaks_;
    std::vector<long long> peak_segments_;
    long long segment_id_ = 0;
    std::vector<float> onset_values_;
    std::vector<float> peak_values_;
    std::vector<std::array<int,5>> processed_fiducials_;
};
