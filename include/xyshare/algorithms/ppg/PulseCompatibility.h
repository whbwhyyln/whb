#pragma once
#include "xyshare/algorithms/ppg/PPGPulsePro.h"
#include <algorithm>
namespace xyshare {
// 无capacity参数的旧接口保留ABI，调用方仍须自行提供足够缓冲；新代码应使用容量安全C API。
inline int copyPulseRr(PPGPulsePro* p,int* out){
    if(!p||!out)return 0;const auto rr=p->rrMilliseconds();std::copy(rr.begin(),rr.end(),out);return int(rr.size());
}
inline int copyPulsePeakFeatures(PPGPulsePro* p,int* positions,float* values){
    if(!p||!positions||!values)return 0;const auto& pos=p->peaks();const auto& val=p->peakValues();
    const int n=int(std::min(pos.size(),val.size()));std::copy_n(pos.begin(),n,positions);std::copy_n(val.begin(),n,values);return n;
}
inline int copyPulseOnsetFeatures(PPGPulsePro* p,int* positions,float* values){
    if(!p||!positions||!values)return 0;const auto& pos=p->onsets();const auto& val=p->onsetValues();
    const int n=int(std::min(pos.size(),val.size()));std::copy_n(pos.begin(),n,positions);std::copy_n(val.begin(),n,values);return n;
}
inline int copyPulsePeaks(PPGPulsePro* p,int* positions){
    if(!p||!positions)return 0;const auto& pos=p->peaks();std::copy(pos.begin(),pos.end(),positions);return int(pos.size());
}
// 旧7项APG结果接口转接最佳质量段，不再重走旧APPG特征检测。
// 老契约为两路1000点波形、3项长度、至少5项特征、7项结果；不足时返回全0结果。
inline void writeLegacyApg(PPGPulsePro* pulse,double* ppg,double* apg,int* lengths,int* features,double* result){
    if(!pulse||!ppg||!apg||!lengths||!features||!result)return;
    std::fill_n(lengths,3,0);std::fill_n(result,7,0.0);std::fill_n(features,5,-1);
    std::vector<double> velocity(1000);int points[14]{};float quality=-1;
    const int n=pulse->getBestPpgSingleBeat(ppg,velocity.data(),apg,1000,points,&quality);
    if(n<=0)return;
    std::vector<double> p(pulse->sampleRate()*10),a(p.size()),v(p.size());int f[5]{};double amps[5]{},indices[14]{};
    pulse->getAPPGIndex_New(p.data(),a.data(),v.data(),f,amps,indices);
    lengths[0]=lengths[1]=n;lengths[2]=5;
    for(int i=0;i<5;++i)features[i]=points[8+i];
    result[0]=indices[8];result[1]=indices[13];result[2]=indices[7];
    std::copy_n(indices+9,4,result+3);
}
}
