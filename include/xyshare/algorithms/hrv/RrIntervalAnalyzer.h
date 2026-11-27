#pragma once

#include "xyshare/algorithms/hrv/HrvStatisticsKernel.h"

// 直接以毫秒级 RR 间期计算 HRV。与 ComputeHRV 并存，便于逐项对比。
// 除频域重采样的存储方式外，异常值、时域、频域、精神压力及非线性指标
// 均调用现有 ComputeHRV 算法；不会构造按 ECG 采样点展开的零填充数组。
class ComputeHRVCompact
{
public:
    explicit ComputeHRVCompact(int sampleRate = 500);

    void SetUserInfo(int age, int sex);
    void SetAgeScoringWeight(double weight) { ageScoringWeight_ = weight; }

    // 输入：依时间顺序排列的 RR 间期，单位 ms，不含零值。
    // 样本不足时返回零初始化结果；每次调用均重置内部状态。
    HRVIndex Compute(const std::vector<int>& rrMs);

private:
    int sampleRate_;
    int age_ = 30;
    double ageScoringWeight_ = 1.0;
    int sex_ = 0;
};
