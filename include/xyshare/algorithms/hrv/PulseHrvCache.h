#pragma once
#include "xyshare/algorithms/hrv/RrIntervalAnalyzer.h"
#include "xyshare/algorithms/hrv/HrvResultMapping.h"
#include "xyshare/algorithms/ppg/PPGPulsePro.h"
namespace xyshare {
// PPG设备专用HRV缓存：只接收毫秒RR，禁止接收旧提取器的零填充峰缓冲区。
// ECG/呼吸等其它信号不经过此类，它们仍使用各自检测器和计算流程。
class PulseHrvCache {
public:
    explicit PulseHrvCache(int fs,double ageScoringWeight=1.0):engine_(fs){
        engine_.SetAgeScoringWeight(ageScoringWeight);
    }
    void SetUserInfo(int age,int sex){engine_.SetUserInfo(age,sex);last_={};previous_.clear();}
    void update(PPGPulsePro* pulse){
        auto rr=pulse?pulse->rrMilliseconds():std::vector<int>{};
        if(rr.size()>660)rr.erase(rr.begin(),rr.end()-660);
        if(rr==previous_)return;
        previous_=rr;last_=rr.size()>=4?engine_.Compute(rr):HRVIndex{};
    }
    HRVIndex getResult()const{return last_;}
    void Cal_HistogramData(int* x,int* y,int bins)const{
        if(!x||!y||bins<1||bins>2000)return;
        const int width=2000/bins;
        for(int i=0;i<bins;++i){x[i]=width*i;y[i]=0;}
        for(int rr:last_.rr)if(rr>0)++y[std::min(bins-1,rr/width)];
    }
private:
    ComputeHRVCompact engine_;
    HRVIndex last_{};
    std::vector<int> previous_;
};
}
