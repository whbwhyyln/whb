#pragma once
#include "xyshare/algorithms/hrv/HRVIndex.h"
#include "xyshare/algorithms/ppg/DevicePpgApi.h"
#include <algorithm>
namespace xyshare {
// 唯一的指标下标映射。旧设备数组接口与新结构体接口必须调用此处，防止顺序漂移。
inline void mapHrv(const HRVIndex& h, PPG_HRV_RESULT& out) {
    const double time[]{double(h.time.RR_mean),double(h.time.RR_DRR),double(h.time.NN50),h.time.pNN50,
        h.time.RR_SDNN,h.time.RR_CV,h.time.SDSD,h.time.RR_RMSSD,h.time.Psi,h.time.ApEn,
        double(h.time.MaxHrt),double(h.time.MinHrt),double(h.time.MeanHrt),double(h.time.AbnormalHeartNum)};
    const double frequency[]{h.freq.VLF,h.freq.LF,h.freq.HF,h.freq.TP,h.freq.LFnorm,h.freq.HFnorm,h.freq.LFHF};
    const double pressure[]{h.mp.EmotionScore,h.mp.MsiScore,h.mp.SdnnScore,h.mp.PsiScore,h.mp.lfScore,h.mp.TotalScore};
    const double autonomic[]{h.mp.tpScore,h.mp.AnsScore,h.mp.hfScore};
    const double nonlinear[]{h.non.SD1,h.non.SD2,h.non.VAI,h.non.VLI};
    std::copy_n(time,14,out.time);std::copy_n(frequency,7,out.frequency);
    std::copy_n(pressure,6,out.pressure);std::copy_n(autonomic,3,out.autonomic);std::copy_n(nonlinear,4,out.nonlinear);
}
inline void writeLegacyHrv(const HRVIndex& h,double* time,double* frequency,double* pressure,double* autonomic,double* nonlinear) {
    PPG_HRV_RESULT mapped{};mapHrv(h,mapped);
    if(time)std::copy_n(mapped.time,14,time);if(frequency)std::copy_n(mapped.frequency,7,frequency);
    if(pressure)std::copy_n(mapped.pressure,6,pressure);if(autonomic)std::copy_n(mapped.autonomic,3,autonomic);
    if(nonlinear)std::copy_n(mapped.nonlinear,4,nonlinear);
}
}
