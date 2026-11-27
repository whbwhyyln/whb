#pragma once
#include "xyshare/config/Config.h"
#include "PpgApiTypes.h"
// 兼容工具；设备公开头文件仍逐个列出完整声明与参数说明。
#define PPG_DECLARE_INTERNAL_DEVICE_API(PREFIX) \
PPG_EXTERN PPG_ANALYSIS_API int PREFIX##_setProcessedPpgFilter(int bandpassEnabled,double lowHz,double highHz,int order,double stopbandDb,int smoothingEnabled,int windowMs); \
PPG_EXTERN PPG_ANALYSIS_API int PREFIX##_getBestPpgStatistics(double* mean,double* median,double* stddev,double* p25,double* p75,double* iqr,double* skew,double* kurtosis,double* mad,int capacity,float* quality); \
PPG_EXTERN PPG_ANALYSIS_API int PREFIX##_getBestPpgStatisticName(int index,char* name,int capacity); \
PPG_EXTERN PPG_ANALYSIS_API int PREFIX##_getPpgAnalysisSampleRate(void); \
PPG_EXTERN PPG_ANALYSIS_API int PREFIX##_getPpgRR(int* rr,int capacity); \
PPG_EXTERN PPG_ANALYSIS_API int PREFIX##_getProcessedPpg(double* ppg,int capacity); \
PPG_EXTERN PPG_ANALYSIS_API int PREFIX##_getProcessedPpgFiducials(int* on,int* sp,int* dn,int* dp,int* off,int capacity);
#define PPG_DECLARE_DEVICE_API(PREFIX) \
PPG_EXTERN PPG_ANALYSIS_API void PREFIX##_SetUserInfo(int age, int sex); \
PPG_EXTERN PPG_ANALYSIS_API int PREFIX##_getPpgHrvResult(PPG_HRV_RESULT* out,int* rr,int rrCapacity,double* frequency,double* power,int spectrumCapacity,int* histogramX,int* histogramY,int histogramCapacity); \
PPG_EXTERN PPG_ANALYSIS_API int PREFIX##_getBestPpgSingleBeat(double* ppg,double* vpg,double* apg,int capacity,int* fiducials,float* quality); \
PPG_EXTERN PPG_ANALYSIS_API int PREFIX##_getBestPpgApgIndices(double* res); \
PPG_EXTERN PPG_ANALYSIS_API float PREFIX##_getPpgAnalysisQuality(void); \
PPG_DECLARE_INTERNAL_DEVICE_API(PREFIX)
