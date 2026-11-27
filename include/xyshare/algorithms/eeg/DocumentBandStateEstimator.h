#pragma once
#include "xyshare/algorithms/spectral/FFTAlg.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace xyshare {
struct DocumentBandState {
    double attention=std::numeric_limits<double>::quiet_NaN();
    double relaxation=std::numeric_limits<double>::quiet_NaN();
    std::array<double,5> fractions{}; // delta/theta/alpha/beta/gamma，和为1。
    int validSegments=0;
};

// 文档只规定频段方向，没有评分系数。本实现采用透明的相对功率百分比，
// 不用事件标签、时间位置或既有拟合系数，不把文档30/70分档当作已验证阈值。
// 输入为设备现有分析链的脑电（含其原有滤波/可选去眼电），不修改该信号。
class DocumentBandStateEstimator {
public:
    // 模式2：α占比65% + α/β比值项35%，两项都先换算为0–100分。
    // 比值r=Pα/Pβ用r/(1+r)映射，等价于Pα/(Pα+Pβ)，避免β为0时除零。
    // 不使用记录拟合系数、阶段标签或跨窗平滑；模式0/1保持原结果。
    // 固定评分标定：加权分60→80，端点0/100不变，区间内严格单调。
    // 仅改变评分刻度；不提升信号质量或分类准确率，不读取实验标签。
    static double calibrateWeightedRelaxation(double score) {
        if(!std::isfinite(score))return std::numeric_limits<double>::quiet_NaN();
        const double x=std::clamp(score/100.,0.,1.);
        return 100.*16.*x*x/(16.*x*x+9.*(1.-x)*(1.-x));
    }
    static double weightedAlphaBetaRelaxation(const DocumentBandState& state) {
        if(!std::isfinite(state.relaxation))return std::numeric_limits<double>::quiet_NaN();
        const double alpha=state.fractions[2],beta=state.fractions[3];
        if(!std::isfinite(alpha)||!std::isfinite(beta)||alpha<0||beta<0||alpha+beta<=1e-12)
            return std::numeric_limits<double>::quiet_NaN();
        const double alphaScore=100.*alpha;
        const double ratioScore=100.*alpha/(alpha+beta);
        return calibrateWeightedRelaxation(.65*alphaScore+.35*ratioScore);
    }
    static DocumentBandState evaluate(const double* signal,int count,int fs) {
        DocumentBandState out;
        if(!signal || fs<100 || fs>2000 || count<1) return out;
        int length=1;while(length<2*fs)length*=2;
        if(count<length)return out;
        const double pi=3.14159265358979323846;
        std::vector<double> input(length),frequency(length),power(length);
        const std::array<double,6> edges{.5,4,8,13,30,45};
        std::array<double,5> energies{};
        int attempted=0;
        for(int start=0;start+length<=count;start+=length/2){
            ++attempted;double mean=0;bool finite=true;
            for(int i=0;i<length;++i){finite&=std::isfinite(signal[start+i]);mean+=signal[start+i];}
            if(!finite)continue;
            mean/=length;double square=0,peak=0;
            for(int i=0;i<length;++i){const double v=signal[start+i]-mean;square+=v*v;peak=std::max(peak,std::abs(v));}
            const double rms=std::sqrt(square/length);
            if(!std::isfinite(rms)||rms<=1e-12||peak>8*rms)continue;
            for(int i=0;i<length;++i)
                input[i]=(signal[start+i]-mean)*(.5-.5*std::cos(2*pi*i/length));
            FFT2(input.data(),frequency.data(),power.data(),length,fs);
            const double df=double(fs)/length;
            std::array<double,5> segment{};
            for(int i=1;i<=length/2;++i){
                if(!std::isfinite(power[i])||power[i]<0)continue;
                const double left=frequency[i]-df/2,right=frequency[i]+df/2;
                // 按频率桶与频段的重叠比例积分，避免13Hz等边界整桶跳变。
                for(int b=0;b<5;++b){
                    const double overlap=std::max(0.,std::min(right,edges[b+1])-std::max(left,edges[b]));
                    segment[b]+=power[i]*overlap/df;
                }
            }
            double total=0;for(double x:segment)total+=x;
            if(!std::isfinite(total)||total<=1e-24)continue;
            for(int b=0;b<5;++b)energies[b]+=segment[b];
            ++out.validSegments;
        }
        if(out.validSegments==0||out.validSegments*2<attempted)return out;
        double total=0;for(double x:energies)total+=x;
        if(!std::isfinite(total)||total<=1e-24)return out;
        for(int b=0;b<5;++b)out.fractions[b]=energies[b]/total;
        out.attention=std::clamp(100*(out.fractions[3]+out.fractions[4]),0.,100.);
        out.relaxation=std::clamp(100*out.fractions[2],0.,100.);
        return out;
    }
};
}
