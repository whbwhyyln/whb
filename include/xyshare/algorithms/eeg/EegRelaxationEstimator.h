#pragma once
#include "xyshare/algorithms/spectral/FFTAlg.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace xyshare {
// 单导Fp1事件数据适配评分。训练标签仅用于离线建模，运行时不读取时间/事件。
// 分数表示频谱形态与已标注闭眼冥想样本的接近程度，不是临床放松度概率。
class EegRelaxationEstimator {
public:
    // 三个无量纲对数比：log((θ+α)/β)、log(α/β)、log(γ/(θ+α+β))。
    // 每个特征取子段中位数；无绝对幅度输入，不按本段时间位置赋分。
    static bool extract(const double* signal,int count,int fs,std::array<double,3>& features,bool allowSlowDominance=false) {
        if(!signal||fs<100||fs>2000||count<1)return false;
        int length=1;while(length<2*fs)length*=2;
        if(count<length)return false;
        std::vector<double> input(length),frequency(length),power(length);
        std::array<std::vector<double>,3> values;
        const int hop=length/2;int attempted=0;
        for(int start=0;start+length<=count;start+=hop) {
            ++attempted;double mean=0;bool finite=true;
            for(int i=0;i<length;++i){const double v=signal[start+i];finite&=std::isfinite(v);mean+=v;}
            if(!finite)continue;
            mean/=length;double square=0,peak=0;
            for(int i=0;i<length;++i){const double v=signal[start+i]-mean;square+=v*v;peak=std::max(peak,std::abs(v));}
            const double rms=std::sqrt(square/length);
            if(!std::isfinite(rms)||rms<=1e-12||peak>8*rms)continue;
            for(int i=0;i<length;++i)input[i]=(signal[start+i]-mean)*(.5-.5*std::cos(2*3.14159265358979323846*i/length));
            FFT2(input.data(),frequency.data(),power.data(),length,fs);
            double delta=0,theta=0,alpha=0,beta=0,gamma=0;
            for(int i=1;i<=length/2;++i){const double f=frequency[i],p=power[i];
                if(f>=1&&f<4)delta+=p;
                else if(f>=4&&f<8)theta+=p;
                else if(f>=8&&f<13)alpha+=p;
                else if(f>=13&&f<30)beta+=p;
                else if(f>=30&&f<40)gamma+=p;
            }
            const double total=delta+theta+alpha+beta+gamma;
            const double scored=theta+alpha+beta+gamma;
            if(!std::isfinite(total)||total<=1e-24)continue;
            // 双导保留1Hz起的低频，不能直接复用单导3Hz带通下的65%慢波门。
            // 双导仅在4–40Hz成分不足总能量0.1%时拒绝评分，避免纯漂移/数值残余。
            if(allowSlowDominance ? scored/total<.001 : delta/total>.65)continue;
            // 双导数值下限也以真正参与模型的4–40Hz能量为基准。
            const double floor=(allowSlowDominance?scored:total)*1e-6;
            values[0].push_back(std::log(std::max(theta+alpha,floor)/std::max(beta,floor)));
            values[1].push_back(std::log(std::max(alpha,floor)/std::max(beta,floor)));
            values[2].push_back(std::log(std::max(gamma,floor)/std::max(theta+alpha+beta,floor)));
        }
        if(values[0].empty()||int(values[0].size())*2<attempted)return false;
        for(int k=0;k<3;++k){auto& v=values[k];std::sort(v.begin(),v.end());const auto n=v.size();features[k]=n%2?v[n/2]:(v[n/2-1]+v[n/2])*.5;}
        return true;
    }
    static double scoreFeatures(const std::array<double,3>& features) {
        // MODEL_COEFFICIENTS：离线平衡逻辑回归拟合，数值及验证划分见模型说明。
        constexpr std::array<double,3> weights{1.5405094866299429,1.7302152804859643,-2.9549022009604586};
        double z=-5.8127961487447619;
        for(int k=0;k<3;++k){if(!std::isfinite(features[k]))return std::numeric_limits<double>::quiet_NaN();z+=weights[k]*features[k];}
        z=std::clamp(z,-30.,30.);
        return 100/(1+std::exp(-z));
    }
    double evaluate(const double* signal,int count,int fs,bool smooth,bool allowSlowDominance=false) {
        std::array<double,3> features;
        if(!extract(signal,count,fs,features,allowSlowDominance)){reset();return std::numeric_limits<double>::quiet_NaN();}
        const double target=scoreFeatures(features);
        // 与原新版一致的确定性平滑；每秒查询时约4秒时间常数。
        previous_=smooth&&ready_?previous_+.25*(target-previous_):target;ready_=true;
        return previous_;
    }
    void reset(){ready_=false;previous_=0;}
private:
    bool ready_=false;
    double previous_=0;
};
}
