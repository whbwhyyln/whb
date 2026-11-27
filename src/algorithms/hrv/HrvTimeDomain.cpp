#include "HrvComputeModules.h"
#include "xyshare/algorithms/hrv/HRVParamTable.h"
#include "xyshare/algorithms/spectral/FFTAlg.h"
#include "xyshare/core/numeric/VectorPro.h"
#include <algorithm>
#include <cmath>
#include <vector>

// HrvTimeDomain: preserve the original arithmetic and iteration order for result parity.

void HrvTimeDomain::Compute_TimeIndex(ComputeHRV& h)
{
    auto& rrInterval = h.rrInterval;
    auto& hrvIndex = h.hrvIndex;

    int rr_len = rrInterval.size();
    // 直接读取已清理的 RR 序列，避免每次时域计算都复制整个缓冲区。
    // 下方的遍历和求和次序保持不变。
    const std::vector<int>& filtered_RRDataBuf = rrInterval;
    if (rr_len > 1)
    {
        // 计算统计量
        double rr_min = *std::min_element(filtered_RRDataBuf.begin(), filtered_RRDataBuf.end());
        double rr_max = *std::max_element(filtered_RRDataBuf.begin(), filtered_RRDataBuf.end());
        double rr_mean = std::accumulate(filtered_RRDataBuf.begin(), filtered_RRDataBuf.end(), 0.0) / rr_len;

        std::vector<int> diff_rr;
        diff_rr.reserve(rr_len - 1);
        double diff_rr_mean = 0.0;
        for (int i = 0; i < rr_len - 1; i++)
        {
            int diff = filtered_RRDataBuf[i + 1] - filtered_RRDataBuf[i];
            diff_rr.push_back(diff);
            diff_rr_mean += diff;
        }
        diff_rr_mean /= (rr_len - 1);

        double DRR = rr_max - rr_min;
        double MeanNN = rr_mean;
        double MeanHrt = 60000.0 / MeanNN;
        double MaxHrt = 60000.0 / rr_min;
        double MinHrt = 60000.0 / rr_max;

        // SDNN：RR 与均值偏差平方和的均方根
        double sqDevSum = 0.0;
        for (int i = 0; i < rr_len; i++)
        {
            double tmp_d = filtered_RRDataBuf[i] - MeanNN;
            sqDevSum += tmp_d * tmp_d;
        }
        double Sdnn = std::sqrt(sqDevSum / rr_len);
        double CV = Sdnn / MeanNN * 100;

        int NN50 = 0;
        double diffVarSum = 0.0;
        for (int i = 0; i < rr_len - 1; i++)
        {
            double diff = diff_rr[i] - diff_rr_mean;
            diffVarSum += diff * diff;
            if (std::abs(filtered_RRDataBuf[i + 1] - filtered_RRDataBuf[i]) > 50)
                NN50++;
        }
        double pNN50 = static_cast<double>(NN50) / (rr_len - 1);
        double SDSD = std::sqrt(diffVarSum / (rr_len - 1));

        double Rmssd = 0.0;
        for (int i = 1; i < rr_len; i++)
        {
            double diff = filtered_RRDataBuf[i] - filtered_RRDataBuf[i - 1];
            Rmssd += diff * diff;
        }
        Rmssd = std::sqrt(Rmssd / (rr_len - 1));
        double psi=h.Cacul_Psi(filtered_RRDataBuf, rr_len);
        double apen = h.Cacul_Apen(rr_len, filtered_RRDataBuf);
        // 输出结果
        hrvIndex.time.RR_mean = MeanNN;
        hrvIndex.time.RR_DRR = DRR;
        hrvIndex.time.NN50 = NN50;
        hrvIndex.time.pNN50 = pNN50;
        hrvIndex.time.RR_SDNN = Sdnn;
        hrvIndex.time.RR_CV = CV;
        hrvIndex.time.SDSD = SDSD;
        hrvIndex.time.RR_RMSSD = Rmssd;
        hrvIndex.time.Psi = psi;
        hrvIndex.time.ApEn = apen;

        hrvIndex.time.MaxHrt = MaxHrt;
        hrvIndex.time.MinHrt = MinHrt;
        hrvIndex.time.MeanHrt = MeanHrt;

    }
}

double HrvTimeDomain::Cacul_Psi(ComputeHRV& h, const std::vector<int>& rr_buf, int rr_len)
{

    if (rr_len <= 0) return 0.0; // 处理空数组的情况

    int maxRR = 300;
    int minRR = 2000;

    // 找出最大和最小的 RR 间期
    for (int i = 0; i < rr_len; ++i)
    {
        int rr = rr_buf.at(i);
        if (rr > 300 && rr < 2000)
        {
            maxRR = std::max(maxRR, rr);
            minRR = std::min(minRR, rr);
        }
    }

    double drr = (double)(maxRR - minRR) / 1000.0; // 计算极差（秒）

    std::vector<int> Hist(170, 0); // 初始化直方图

    // 填充直方图
    for (int i = 0; i < rr_len; ++i)
    {
        int rr = rr_buf.at(i);
        if (rr > 300 && rr < 2000)
        {
            int index = (rr - 300) / 10;
            Hist[index]++;
        }
    }

    // 找出直方图中的最大值及其索引
    auto max_it = std::max_element(Hist.begin(), Hist.end());
    int vmax_index = std::distance(Hist.begin(), max_it);
    int vmax = *max_it;

    double vmax_percent = (double)vmax / rr_len * 100.0;

    double v_duration_time = 0.0; // 处于最大直方图的总持续时间

    // 计算处于最大直方图的总持续时间
    for (int i = 0; i < rr_len; ++i)
    {
        double c_rr = rr_buf.at(i);
        if (c_rr >= vmax_index * 10.0 + 300.0 && c_rr < (vmax_index + 1) * 10.0 + 300.0)
        {
            v_duration_time += c_rr / 1000.0;
        }
    }

    double res = vmax_percent / (v_duration_time / vmax * 2.0 * drr);
    return res;
}

double HrvTimeDomain::Cacul_Apen(ComputeHRV& h, int rr_len,  const std::vector<int>& rr_buf)
{

    if (rr_len < 2) return 0.0; // 边界条件处理

    // 计算均值和标准差
    double rr_sum = 0.0;
    double var_sum = 0.0;

    for (int i = 0; i < rr_len; i++) {
        rr_sum += rr_buf.at(i);
    }
    double rr_mean = rr_sum / rr_len;

    for (int i = 0; i < rr_len; i++) {
        double diff = rr_buf.at(i) - rr_mean;
        var_sum += diff * diff;
    }
    double rr_std = std::sqrt(var_sum / rr_len);

    // 计算 ApEn
    double threshold = rr_std * 0.2;
    int match_count_1 = 0; // 匹配长度为 1 的情况
    int match_count_2 = 0; // 匹配长度为 2 的情况

    for (int i = 0; i < rr_len - 1; i++) {
        for (int j = 0; j < rr_len - 1; j++) {
            if (std::abs(rr_buf.at(j) - rr_buf.at(i)) <= threshold &&
                std::abs(rr_buf.at(j + 1) - rr_buf.at(i + 1)) <= threshold) {
                match_count_1++;
            }
        }
    }

    for (int i = 0; i < rr_len - 2; i++) {
        for (int j = 0; j < rr_len - 2; j++) {
            if (std::abs(rr_buf.at(j) - rr_buf.at(i)) <= threshold &&
                std::abs(rr_buf.at(j + 1) - rr_buf.at(i + 1)) <= threshold &&
                std::abs(rr_buf.at(j + 2) - rr_buf.at(i + 2)) <= threshold) {
                match_count_2++;
            }
        }
    }

    double apen_1 = static_cast<double>(match_count_1) / ((rr_len - 1) * (rr_len - 1));
    double apen_2 = static_cast<double>(match_count_2) / ((rr_len - 2) * (rr_len - 2));

    if (apen_2 == 0.0) return 0.0; // 避免除以零
    return std::log(apen_1 / apen_2);
}
