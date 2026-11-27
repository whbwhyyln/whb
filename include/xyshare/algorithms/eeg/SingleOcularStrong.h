#pragma once
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <stdexcept>
// 250Hz单导增强版：与Python参考使用相同SOS、稳态初值和奇对称延拓。
// 仅抑制候选区间的0.3–6Hz分量，不限幅，不声称分离真实眼电。
namespace xyshare { namespace single_ocular {
struct Section {double b0,b1,b2,a0,a1,a2,z0,z1;};
inline double median(std::vector<double> v){if(v.empty())return 0;std::sort(v.begin(),v.end());const auto n=v.size();return n%2?v[n/2]:(v[n/2-1]+v[n/2])/2;}
inline std::vector<double> zeroPhase(const std::vector<double>& x,const std::vector<Section>& sections,int requestedPad){
    if(x.size()<2)return x;const int pad=std::min(requestedPad,int(x.size())-1);std::vector<double> y;y.reserve(x.size()+2*pad);
    for(int i=pad;i>0;--i)y.push_back(2*x.front()-x[i]);y.insert(y.end(),x.begin(),x.end());
    for(int i=1;i<=pad;++i)y.push_back(2*x.back()-x[x.size()-1-i]);
    auto pass=[&]{const double initial=y.front();for(auto s:sections){double z0=s.z0*initial,z1=s.z1*initial;for(auto& v:y){const double result=s.b0*v+z0;z0=s.b1*v-s.a1*result+z1;z1=s.b2*v-s.a2*result;v=result;}}};
    pass();std::reverse(y.begin(),y.end());pass();std::reverse(y.begin(),y.end());return {y.begin()+pad,y.end()-pad};
}
inline std::vector<double> detect(const std::vector<double>& x){return zeroPhase(x,{{7.8065535864077563e-05,0.00015613107172815513,7.8065535864077563e-05,1,-1.9166292410880583,0.92555467294111193,0.034907596625623365,-0.032303077563639669},{1,0,-1,1,-1.9144785084177931,0.9156892158611577,-0.034985662161490398,-0.034985662161484257},{1,-2,1,1,-1.9893385827438674,0.98950972180025498,-0,0}},21);}
inline std::vector<double> slow(const std::vector<double>& x){return zeroPhase(x,{{5.3177145063886332e-08,1.0635429012777266e-07,5.3177145063886332e-08,1,-0.99248845988519474,0,2.8264395150968498e-05,5.3177145063886332e-08},{1,1,0,1,-1.9924319310948932,0.99248856623948534,0.999971682428904,-0.99248856624067638}},12);}
inline std::vector<double> component(const std::vector<double>& x){return zeroPhase(x,{{0.00037068337429802971,0.00074136674859605941,0.00037068337429802971,1,-0.8595285603875743,0,0.010184725620463641,0.00037068337429802971},{1,1,0,1,-1.8391591091466468,0.86026992713617023,0.98944459100523718,-0.86026992713616923}},12);}
inline std::vector<double> process(const std::vector<double>& x,std::vector<std::pair<int,int>>* events=nullptr){
    if(events)events->clear();
    if(x.empty())return {};for(double v:x)if(!std::isfinite(v))throw std::invalid_argument("nonfinite EEG");
    auto low=detect(x);const double med=median(low);std::vector<double> deviation;for(double v:low)deviation.push_back(std::abs(v-med));
    const double mad=1.4826*median(deviation),threshold=std::max(3.5*mad,20.);const int n=int(x.size());
    std::vector<int> candidates;
    for(int i=1;i<n-1;++i){if(deviation[i]<threshold||deviation[i]<=deviation[i-1])continue;int end=i;while(end+1<n&&deviation[end+1]==deviation[i])++end;if(end+1<n&&deviation[i]>deviation[end+1])candidates.push_back((i+end)/2);i=end;}
    // scipy.find_peaks先做distance抑制，再检查prominence。
    std::sort(candidates.begin(),candidates.end(),[&](int a,int b){return deviation[a]>deviation[b];});std::vector<int> kept;
    for(int i:candidates){bool near=false;for(int j:kept)if(std::abs(i-j)<113){near=true;break;}if(!near)kept.push_back(i);}
    std::sort(kept.begin(),kept.end());std::vector<std::pair<int,int>> intervals;
    for(int peak:kept){double lm=deviation[peak],rm=lm;for(int j=peak;j>=0&&deviation[j]<=deviation[peak];--j)lm=std::min(lm,deviation[j]);for(int j=peak;j<n&&deviation[j]<=deviation[peak];++j)rm=std::min(rm,deviation[j]);if(deviation[peak]-std::max(lm,rm)<2*mad)continue;
        int left=peak,right=peak;while(left>0&&deviation[left]>.2*threshold&&peak-left<175)--left;while(right<n-1&&deviation[right]>.2*threshold&&right-peak<175)++right;
        left=std::max(0,left-40);right=std::min(n,right+41);if(!intervals.empty()&&left<=intervals.back().second)intervals.back().second=std::max(intervals.back().second,right);else intervals.emplace_back(left,right);
    }
    std::vector<double> mask(n,0);
    // Python前版Tukey窗仅端点为0；增强版仅使用其非零掩码，再扩边0.2秒。
    for(auto interval:intervals)for(int i=std::max(0,interval.first+1-50);i<std::min(n,interval.second-1+50);++i)mask[i]=1;
    // 返回增强候选覆盖区间，不包含Gaussian渐变尾部；不重复检测或从输出波形反推。
    if(events)for(int first=0;first<n;){if(mask[first]==0){++first;continue;}int end=first+1;while(end<n&&mask[end]>0)++end;events->emplace_back(first,end);first=end;}
    std::array<double,121> kernel{};double sum=0;for(int k=-60;k<=60;++k){kernel[k+60]=std::exp(-.5*k*k/225.);sum+=kernel[k+60];}for(auto& v:kernel)v/=sum;
    auto baseline=slow(x),artifact=component(x);auto y=x;
    for(int i=0;i<n;++i){double weight=0;for(int k=-60;k<=60;++k){int j=i+k;while(j<0||j>=n)j=j<0?-j-1:2*n-j-1;weight+=kernel[k+60]*mask[j];}y[i]-=.98*weight*(artifact[i]-baseline[i]);}
    return y;
}
}}
