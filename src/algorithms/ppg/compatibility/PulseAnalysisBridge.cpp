#include "xyshare/algorithms/ppg/compatibility/PulseAnalysisBridge.h"
#include "xyshare/algorithms/ppg/ApgIndices.h"
bool AppgPro::getIndicesFromFeatures(const double* amplitudes,double k,double* result)const {
    return ppg::computeApgIndices(amplitudes,k,age_,result);
}
void AppgPro::getAPPGIndex_New(double* ppg,double* apg,double* vpg,int* features,double* amplitudes,double* result){
    pulse_analysis_.getAPPGIndex_New(ppg,apg,vpg,features,amplitudes,result);
}
