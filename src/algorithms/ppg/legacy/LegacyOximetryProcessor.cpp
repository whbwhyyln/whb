//
// Created by haiBin on 2024/12/9.
//
#include "xyshare/algorithms/ppg/legacy/LegacyOximetryProcessor.h"
#include <math.h>
#include <algorithm>
#include <cmath>

RealTimePPGFeatsExtract::RealTimePPGFeatsExtract(int sampleRate,DeviceType dt) {
    this->SampleRate=sampleRate;
    SampleNum=0;
    for (int i = 0; i < SampleRate/5 + 1; i++)
        PPGWindow.push_back(0);

    smallest = SampleRate * 60 / 220;
    lastPeak = 0;lastOnset = 0;
    peakPos.clear(); valleyPos.clear();
    peakPosVal.clear(); valleyPosVal.clear();

    peak_data_buffer.clear();
    RealAnaLen = 6;
    realTimePPGIndexComp = new RealTimePPGIndexComp(sampleRate,dt);
    realTimeBloodPressureComp = new RealTimeBloodPressureComp(sampleRate);
    hr = 0;
    spox = 0;
    perfusion = 0;
    sbp = 0;
    dbp = 0;
    isDropped = false;
}

RealTimePPGFeatsExtract::~RealTimePPGFeatsExtract() {
    delete realTimePPGIndexComp;
    delete realTimeBloodPressureComp;
}

void RealTimePPGFeatsExtract::setDropped(bool dropped) {
    if (isDropped == dropped)
        return; // 状态未变化，无需处理
    isDropped = dropped;
}

namespace {
// 窗中心是候选极值；相等样点仍算极值，与原逐点比较一致。
bool IsWindowExtremum(const std::vector<float>& window, int radius, bool peak)
{
    const float center = window.at(radius);
    for (int offset = radius; offset >= 1; --offset) {
        const float left = window.at(radius - offset);
        const float right = window.at(radius + offset);
        if (peak ? (center < left || center < right)
                 : (center > left || center > right))
            return false;
    }
    return true;
}
} // namespace

void RealTimePPGFeatsExtract::ExtractFeats(float irppg, float redppg)
{
    if (isDropped)
        return;

    ++SampleNum;
    PPGWindow.erase(PPGWindow.begin());
    PPGWindow.push_back(irppg);
    ir_vec.push_back(irppg);
    red_vec.push_back(redppg);

    // 稀疏 RR 缓冲区与采样序列同步；只保留最近三分钟。
    if (SampleNum > SampleRate * 3 * 60)
        peak_data_buffer.erase(peak_data_buffer.begin());
    peak_data_buffer.push_back(0);

    const int radius = SampleRate / 10;
    const int candidatePos = SampleNum - (radius + 1);
    // 反向波形：原命名中的 peak 对应窗内最小值。
    if (lastPeak > smallest && IsWindowExtremum(PPGWindow, radius, true)) {
        if (candidatePos > 0) {
            peakPos.push_back(candidatePos);
            peakPosVal.push_back(PPGWindow.at(radius));
        }
        peak_data_buffer.back() = lastPeak;
        lastPeak = 0;
    }
    if (lastOnset > smallest && IsWindowExtremum(PPGWindow, radius, false)) {
        if (candidatePos > 0) {
            valleyPos.push_back(candidatePos);
            valleyPosVal.push_back(PPGWindow.at(radius));
        }
        lastOnset = 0;
    }
    ++lastPeak;
    ++lastOnset;
}

int RealTimePPGFeatsExtract::getPeakFeats(int *P,float*pv)
{
    int p_size= peakPos.size();
    int pv_size = peakPosVal.size();
    int len = p_size > pv_size ? pv_size : p_size;
    for (int i = 0; i < len; i++) {
        P[i] = peakPos.at(i);
        pv[i] = peakPosVal.at(i);
    }
    return len;
}

int RealTimePPGFeatsExtract::getValleyFeats(int *V,float *vv)
{
    int v_size = valleyPos.size();
    int vv_size = valleyPosVal.size();
    int len = v_size > vv_size ? vv_size : v_size;
    for (int i = 0; i < len; i++) {
        V[i] = valleyPos.at(i);
        vv[i] = valleyPosVal.at(i);
    }
    return len;
}
void RealTimePPGFeatsExtract::calculate_dc_ac(float* data, int n, float* dc, float* ac) {
    float sum = 0.0;

    // 计算直流分量
    for (int i = 0; i < n; i++) {
        sum += data[i];
    }
    *dc = sum / n;

    // 计算交流分量
    sum = 0.0;
    for (int i = 0; i < n; i++) {
        sum += (data[i] - *dc) * (data[i] - *dc);
    }
    *ac = sqrt(sum / n);
}
float RealTimePPGFeatsExtract::calculate_spo2(float* ir_data, float* red_data, int n)
{
    float ac_ir = 0.0;
    float ac_red = 0.0;
    float dc_ir = 0.0;
    float dc_red = 0.0;

    // 计算AC和DC分量
    calculate_dc_ac(ir_data, n, &dc_ir, &ac_ir);
    calculate_dc_ac(red_data, n, &dc_red, &ac_red);
    // 计算R值
    float r = (ac_red / dc_red) / (ac_ir / dc_ir);

    // 计算血氧饱和度
    return  r;
}

int RealTimePPGFeatsExtract::getRRSerial(int* rr)
{
    // 按原顺序计算均值和总体标准差，再用均值替换离群间隔。
    int rr_len = 0;
    double rr_sum = 0.0;
    for (int value : peak_data_buffer) {
        if (value) {
            rr[rr_len++] = value;
            rr_sum += value;
        }
    }
    if (rr_len == 0)
        return 0;

    const double rr_mean = rr_sum / rr_len;
    double rr_square_sum = 0.0;
    for (int i = 0; i < rr_len; ++i) {
        const double diff = rr[i] - rr_mean;
        rr_square_sum += diff * diff;
    }
    const double rr_std = std::sqrt(rr_square_sum / rr_len);
    for (int i = 0; i < rr_len; ++i) {
        const double value = rr[i];
        if (value > rr_mean + 2 * rr_std || value < rr_mean - 2 * rr_std)
            rr[i] = static_cast<int>(rr_mean);
    }
    return rr_len;
}

int RealTimePPGFeatsExtract::getPeakDataBuf(std::vector<int>& pdb)
{
    pdb.clear();
    const int len = std::min(static_cast<int>(peak_data_buffer.size()), SampleRate * 3 * 60);
    pdb.reserve(len);
    for (int i = 0; i < len; ++i) {
        const int value = peak_data_buffer.at(i);
        pdb.push_back(value > 0 ? value * 1000 / SampleRate : 0);
    }
    return static_cast<int>(pdb.size());
}

void RealTimePPGFeatsExtract::getRealTimeIndex(float* rt)
{
    if (isDropped) {
        std::fill_n(rt, 5, 0.0f);
        return;
    }

    const int peakLen = static_cast<int>(std::min(peakPos.size(), peakPosVal.size()));
    // 周期不足时保持调用方原有缓冲内容，与旧接口行为一致。
    if (peakLen <= RealAnaLen + 1)
        return;

    std::vector<int> validPeakPos(RealAnaLen);
    std::vector<int> validValleyPos(RealAnaLen);
    std::vector<float> validPeakVal(RealAnaLen);
    std::vector<float> validValleyVal(RealAnaLen);
    for (int i = 0; i < RealAnaLen; ++i) {
        const int previousPeak = peakPos[peakLen - RealAnaLen + i - 1];
        const int currentPeak = peakPos[peakLen - RealAnaLen + i];
        // 相邻峰之间重新找谷，避免独立检测的峰谷序列错位。
        // min_element 对相等值选第一个，与 min_List_Index 一致。
        const int valley = static_cast<int>(
            std::min_element(ir_vec.begin() + previousPeak, ir_vec.begin() + currentPeak)
            - ir_vec.begin());
        validPeakPos[i] = currentPeak;
        validPeakVal[i] = peakPosVal[peakLen - RealAnaLen + i];
        validValleyPos[i] = valley;
        validValleyVal[i] = ir_vec.at(valley);
    }

    hr = realTimePPGIndexComp->startHrCompute(validPeakPos.data(), RealAnaLen);
    float dc_ir = 0.0f;
    float dc_red = 0.0f;
    for (int i = validPeakPos[0]; i < validPeakPos[RealAnaLen - 1]; ++i) {
        dc_ir += ir_vec.at(i);
        dc_red += red_vec.at(i);
    }
    float ac_ir = 0.0f;
    float ac_red = 0.0f;
    for (int i = 0; i < RealAnaLen; ++i) {
        ac_ir += validPeakVal[i] - validValleyVal[i];
        ac_red += red_vec.at(validPeakPos[i]) - red_vec.at(validValleyPos[i]);
    }
    spox = realTimePPGIndexComp->startSpoxCompute(dc_ir, dc_red, ac_ir, ac_red);
    perfusion = realTimePPGIndexComp->startPerfusionComp(dc_ir, ac_ir);

    unsigned char bpIndex[2];
    realTimeBloodPressureComp->computeBP(validPeakPos.data(), validValleyPos.data(), RealAnaLen, bpIndex);
    sbp = bpIndex[0];
    dbp = bpIndex[1];
    rt[0] = hr; rt[1] = spox; rt[2] = perfusion; rt[3] = sbp; rt[4] = dbp;
}

void RealTimePPGFeatsExtract::setUserInfo(int age, int sex)
{
    realTimeBloodPressureComp->setUserInfo(age, sex);
}


