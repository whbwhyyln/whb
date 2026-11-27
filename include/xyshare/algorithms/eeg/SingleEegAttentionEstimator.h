#pragma once
#include <algorithm>
#include <cmath>
#include <limits>

namespace xyshare {
// 单导实验评分V1：以002会话三轮的频谱变化标定，不是诊断概率。
// 只读取当前频段能量，不读取时间、实验阶段、按键或受试者编号。
class SingleEegAttentionEstimator {
public:
    static double score(double theta,double alpha,double beta) {
        if(!std::isfinite(theta)||!std::isfinite(alpha)||!std::isfinite(beta)||
           theta<0||alpha<0||beta<0||theta+alpha+beta<=1e-24)return invalid();
        const double floor=(theta+alpha+beta)*1e-9;
        const double feature=std::log(std::max(beta,floor)/std::max(theta+alpha,floor));
        // 三轮等权中位数标定：基线中心约20分、任务中心约80分。
        constexpr double center=0.21706352013965993, slope=2.5034238570202225;
        return 100/(1+std::exp(-std::clamp(slope*(feature-center),-30.,30.)));
    }
    double evaluate(const double* signal,int count,double theta,double alpha,double beta,bool smooth) {
        if(!signal||count<2048){reset();return invalid();}
        double mean=0;
        for(int i=0;i<count;++i){if(!std::isfinite(signal[i])){reset();return invalid();}mean+=signal[i];}
        mean/=count;double sum=0,peak=0;
        for(int i=0;i<count;++i){const double v=signal[i]-mean;sum+=v*v;peak=std::max(peak,std::abs(v));}
        const double rms=std::sqrt(sum/count);
        // 仅拒绝平直/非有限/极端尖峰，并非完整眼电或肌电检测。
        if(!std::isfinite(rms)||rms<=1e-12||peak>10*rms){reset();return invalid();}
        const double target=score(theta,alpha,beta);
        if(!std::isfinite(target)){reset();return invalid();}
        // 建议每秒查询一次；每次查询更新，约4秒时间常数，不使用随机数。
        previous_=smooth&&ready_?previous_+.25*(target-previous_):target;
        ready_=true;return previous_;
    }
    void reset(){ready_=false;previous_=0;}
private:
    static double invalid(){return std::numeric_limits<double>::quiet_NaN();}
    bool ready_=false;double previous_=0;
};
}
