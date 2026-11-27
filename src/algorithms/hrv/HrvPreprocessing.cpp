#include "HrvComputeModules.h"
#include "xyshare/algorithms/hrv/HRVParamTable.h"
#include "xyshare/algorithms/spectral/FFTAlg.h"
#include "xyshare/core/numeric/VectorPro.h"
#include <algorithm>
#include <cmath>
#include <vector>

// HrvPreprocessing: preserve the original arithmetic and iteration order for result parity.

void HrvPreprocessing::PreProRR(ComputeHRV& h, std::vector<int> p_data_buf)
{
    auto& p_data_buf_prepro = h.p_data_buf_prepro;
    auto& hrvIndex = h.hrvIndex;

    p_data_buf_prepro.clear();
    p_data_buf_prepro.reserve(p_data_buf.size());
    // 计算实际rr间期长度
    int dwDataLen = p_data_buf.size();
    int rr_len = 0;
    for (int i = 0; i < dwDataLen; i++)
    {
        if (p_data_buf[i])
            rr_len++;
        p_data_buf_prepro.push_back(p_data_buf.at(i));
    }
    std::vector<int> g_RRDataBuf(rr_len);
    std::vector<int> temp_RRBuf(rr_len);

    // 提取非零数据
    int j = 0;
    for (int i = 0; i < dwDataLen; i++)
    {
        if (p_data_buf[i])
        {
            g_RRDataBuf[j] = temp_RRBuf[j] = p_data_buf[i];
            j++;
        }
    }

    // 计算均值和标准差
    double rr_sum = std::accumulate(g_RRDataBuf.begin(), g_RRDataBuf.end(), 0.0);
    double rr_mean = rr_sum / rr_len;

    double rr_square_sum = 0.0;
    for (int i = 0; i < rr_len; i++)
    {
        double tmp_d = g_RRDataBuf[i] - rr_mean;
        rr_square_sum += tmp_d * tmp_d;
    }
    double sum_sqrt = std::sqrt(rr_square_sum / rr_len);

    // 替换异常数据：将超出均值 ±2 倍标准差的 RR 替换为上一有效值
    int nonnormalBeat = 0;
    int prevRR = static_cast<int>(rr_mean);
    for (int i = 0; i < rr_len; i++)
    {
        double tmp_d = g_RRDataBuf[i];
        if (tmp_d > (rr_mean + 2 * sum_sqrt) || tmp_d < (rr_mean - 2 * sum_sqrt))
        {
            temp_RRBuf[i] = prevRR;
            nonnormalBeat++;
        }
        prevRR = temp_RRBuf[i];
    }

    // 对替换后的序列再做一次 ±30% 离群平滑：当前值相对「两拍前」的有效值偏离过大时，
    // 用相邻两拍有效值的均值替换。比较与赋值顺序与原实现保持一致（结果逐位一致）。
    double cleanSum = std::accumulate(temp_RRBuf.begin(), temp_RRBuf.end(), 0.0);
    double prev1 = cleanSum / rr_len;   // 前一拍有效值（初始为替换后的均值）
    double prev2 = prev1;               // 前两拍有效值（初始同上）

    for (int i = 0; i < rr_len; i++)
    {
        double twoBack = prev1;         // 本次比较用的两拍前基准
        prev1 = prev2;
        prev2 = g_RRDataBuf[i];
        if (prev2 > twoBack * 1.3 || prev2 < twoBack * 0.7)
        {
            g_RRDataBuf[i] = static_cast<int>((twoBack + prev1) * 0.5);
            prev2 = (twoBack + prev1) * 0.5;
        }
    }
    // 更新原始数据
    for (int i = 0, j = 0; i < dwDataLen; i++)
    {
        if (p_data_buf[i])
        {
            p_data_buf_prepro[i] = g_RRDataBuf[j++];
        }
    }
    hrvIndex.time.AbnormalHeartNum = nonnormalBeat;
}

void HrvPreprocessing::PreProRRforfftSpectrum(ComputeHRV& h)
{

    //插值处理
    h.fit_rr();
    //重采样处理
    h.ResampleRR();
    //去均值去趋势处理
    h.PreprocessResampleRR();
}

void HrvPreprocessing::fit_rr(ComputeHRV& h)
{
    auto& p_data_buf_prepro = h.p_data_buf_prepro;
    auto& rr_fit_buf = h.rr_fit_buf;

    // 初始化 rr_fit_buf 为 0.0
    int data_len = p_data_buf_prepro.size();
    rr_fit_buf.clear();
    for (int i = 0; i < data_len; i++)
        rr_fit_buf.push_back(0);

    // 找到第一个非零值
    int first_non_zero = 0;
    for (; first_non_zero < data_len; ++first_non_zero) {
        if (p_data_buf_prepro[first_non_zero] != 0) {
            break;
        }
    }

    // 如果所有值都是 0，直接返回
    if (first_non_zero == data_len) {
        return;
    }

    // 设定插值起点。此处把 p_data_buf_prepro[0] 固定写为 1052（经验初始 RR 值，单位 ms，
    // 约合心率 57bpm）：仅当首样点本身就是有效心跳（first_non_zero == 0）时，
    // 下面的 prev_value 才会读到 1052 并作为第一段插值的起点；常规情况下首样点为 0，
    // 该行对结果无影响。此行为为原实现保留，不做改动。
    p_data_buf_prepro[0] = 1052;
    int prev_index = 0;
    int prev_value = p_data_buf_prepro[first_non_zero];

    for (int i = first_non_zero; i < data_len; ++i) {
        if (p_data_buf_prepro[i] != 0) {
            int current_value = p_data_buf_prepro[i];
            // 插值处理
            if (prev_index < i) {
                int gap = i - prev_index;
                double slope = static_cast<double>(current_value - prev_value) / gap;

                for (int j = prev_index; j < i; ++j) {
                    rr_fit_buf[j] = prev_value + slope * (j - prev_index);
                }
            }

            // 更新前一个值和索引
            prev_value = current_value;
            prev_index = i;
        }
    }

    // 处理末尾部分
    if (prev_index < data_len - 1) {
        for (int i = prev_index; i < data_len; i++)
            rr_fit_buf[i] = static_cast<double>(prev_value);
    }
}

void HrvPreprocessing::ResampleRR(ComputeHRV& h)
{
    auto& rr_fit_buf = h.rr_fit_buf;
    auto& Resample_rr_buf = h.Resample_rr_buf;

    Resample_rr_buf.clear();
    int fit_rr_len = rr_fit_buf.size();
    int j;
    for (j = 0; j < fit_rr_len;  j += 250)
    {
        Resample_rr_buf.push_back(rr_fit_buf[j]);
    }
}

void HrvPreprocessing::PreprocessResampleRR(ComputeHRV& h)
{
    auto& p_data_buf_prepro_freq = h.p_data_buf_prepro_freq;
    auto& Resample_rr_buf = h.Resample_rr_buf;

    int rs_rr_buf_len = Resample_rr_buf.size();
    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_x2 = 0.0;
    // 计算线性回归的系数
    for (int i = 0; i < rs_rr_buf_len; ++i) {
        double x = static_cast<double>(i);
        double y = Resample_rr_buf[i];
        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_x2 += x * x;
    }

    double denominator = sum_x * sum_x - rs_rr_buf_len * sum_x2;
    double slope = (sum_y * sum_x - rs_rr_buf_len * sum_xy) / denominator;
    double intercept = (sum_xy * sum_x - sum_x2 * sum_y) / denominator;

    // 去趋势处理
    p_data_buf_prepro_freq.clear();
    for (int i = 0; i < rs_rr_buf_len; ++i) {
        p_data_buf_prepro_freq.push_back( Resample_rr_buf[i] - (slope * i + intercept));
    }

    // 去均值处理
    double mean = 0.0;
    for (int i = 0; i < rs_rr_buf_len; ++i) {
        mean += p_data_buf_prepro_freq[i];
    }
    mean /= rs_rr_buf_len;
    for (int i = 0; i < rs_rr_buf_len; ++i) {
        p_data_buf_prepro_freq[i] -= mean;
    }
}

void HrvPreprocessing::Cal_HRV_RRInterval(ComputeHRV& h)
{
    auto& p_data_buf_prepro = h.p_data_buf_prepro;
    auto& rrInterval = h.rrInterval;
    auto& hrvIndex = h.hrvIndex;

    int dwDataLen = p_data_buf_prepro.size();
    rrInterval.clear();
    hrvIndex.rr.clear();
    for (int i = 0; i < dwDataLen; i++)
    {
        if (p_data_buf_prepro[i]) {
            rrInterval.push_back(p_data_buf_prepro[i]);
            hrvIndex.rr.push_back(p_data_buf_prepro[i]);
        }
    }
}

void HrvPreprocessing::Cal_HistogramData(ComputeHRV& h, int* HistogramXData, int* HistogramYData, int IntervalNum)
{
    auto& rrInterval = h.rrInterval;

    int rr_valid_len = rrInterval.size();
    for (int i = 0; i < IntervalNum; i++) {
        HistogramXData[i] = 2000 / IntervalNum * i;
        HistogramYData[i] = 0;
    }
    for (int i = 0; i < rr_valid_len; i++)
    {
        unsigned char index = (unsigned char)(rrInterval[i] / (2000 / IntervalNum));
        index = index >= IntervalNum ? IntervalNum - 1 : index;
        HistogramYData[index] = HistogramYData[index] + 1;
    }
}
