//
// Created by haiBinWang on 2024/12/9.
//
#ifndef REALTIMEPPGFEATSEXTRACT_H
#define REALTIMEPPGFEATSEXTRACT_H

#include<vector>
#include "xyshare/core/numeric/VectorPro.h"
#include "xyshare/algorithms/ppg/legacy/RealTimePPGIndexComp.h"
#include "xyshare/algorithms/ppg/legacy/RealTimeBloodPressureComp.h"

using namespace std;
class RealTimePPGFeatsExtract {
public:
    RealTimePPGFeatsExtract(int sampleRate,DeviceType dt);
    ~RealTimePPGFeatsExtract();
    void ExtractFeats(float irppg,float redppg);
    int getPeakFeats(int*P, float* pv);
    int getValleyFeats(int*V, float* vv);
    void calculate_dc_ac(float* data, int n, float* dc, float* ac);
    float calculate_spo2(float* ir_data, float* red_data, int n);
    int getRRSerial(int* rr);
    int getPeakDataBuf(std::vector<int>& pdb);
    void getRealTimeIndex(float* rt);
    void setUserInfo(int age, int sex);
    void setDropped(bool dropped);//设置PPG传感器脱落状态
 
private:
    int SampleRate;
    int SampleNum;
    vector<int> peakPos;//用于记录峰值位置
    vector<int> valleyPos;//用于记录波谷位置
    vector<float> peakPosVal;//用于记录峰值位置的值
    vector<float> valleyPosVal;//用于记录波谷位置的值
    vector<float>PPGWindow;//脉搏波特征提取分析窗，暂存脉搏波形
    vector<int> peak_data_buffer;//记录r波位置0序列，用于计算hrv
    vector<float>ir_vec, red_vec;
    int lastPeak, lastOnset;
    int smallest;
    int RealAnaLen;//实时分析心动周期长度设置，用于分析心率，血氧，灌注指数，收缩压和舒张压
    RealTimePPGIndexComp* realTimePPGIndexComp;
    RealTimeBloodPressureComp* realTimeBloodPressureComp;
    int sbp, dbp;
    float hr, spox, perfusion;
    bool isDropped;//传感器脱落标志：脱落期间不追加数据、不提取峰值谷值特征、实时指标返回0
};


#endif //XY_EEG_SO_REALTIMEPPGFEATSEXTRACT_H


