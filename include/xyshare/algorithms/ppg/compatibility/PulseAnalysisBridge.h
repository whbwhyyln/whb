#pragma once
#include "xyshare/algorithms/ppg/PPGPulsePro.h"
// 设备兼容桥。历史类名仅限内部兼容：不再持有旧APPG缓存或重新提取形态。
// 所有设备共享PPGPulsePro的原始输入、质量、特征、最佳段和RR输出。
class AppgPro {
public:
    explicit AppgPro(int fs):pulse_analysis_(fs){}
    PPGPulsePro& pulseAnalysis(){return pulse_analysis_;}
    int userAge()const{return age_;}
    void inputRawPpg(double sample,bool valid=true){pulse_analysis_.input(sample,valid);}
    void resetPulseAnalysis(){pulse_analysis_.reset();}
    void setUserInfo(int age,int sex){if(pulse_analysis_.setUserInfo(age,sex)){age_=age;}}
    float getPPGSignalQuality()const{return pulse_analysis_.quality();}
    bool getIndicesFromFeatures(const double* amplitudes,double k,double* result)const;
    void getAPPGIndex_New(double* ppg,double* apg,double* vpg,int* features,double* amplitudes,double* result);
private:
    PPGPulsePro pulse_analysis_;
    int age_=18;
};
