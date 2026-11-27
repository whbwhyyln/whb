#include "xyshare/config/Config.h"
#include <algorithm>
#if (SingleBrainPulseBleDeviceLib)
#include "xyshare/devices/eeg/single/SingleBrainPulseBleDeviceLib.h"
#include "xyshare/devices/eeg/single/SingleBrainPulseBle.h"
#include<sstream>
#include<string>


static SingleBrainPulseBle* singleBrainPulseBle = nullptr;
int SingleBrainPPGPulseBleDevice_setEegOcularRemoval(int enabled)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle?singleBrainPulseBle->setEegOcularRemoval(enabled):0;
#else
    return -1;
#endif
}
int SingleBrainPPGPulseBleDevice_getEegOcularRemoval()
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle?singleBrainPulseBle->getEegOcularRemoval():-1;
#else
    return -1;
#endif
}

int SingleBrainPPGPulseBleDevice_getEegOcularIntervals(int* starts,int* ends,int capacity)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle?singleBrainPulseBle->getEegOcularIntervals(starts,ends,capacity):-1;
#else
    return -1;
#endif
}


int SingleBrainPPGPulseBleDevice_getProcessedEeg(double* output,int capacity)
{
    return singleBrainPulseBle?singleBrainPulseBle->getProcessedEeg(output,capacity):-1;
}


int SingleBrainPPGPulseBleDevice_setBrainStateAlgorithm(int mode)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle?singleBrainPulseBle->setBrainStateAlgorithm(mode):-1;
#else
    return -1;
#endif
}



int SingleBrainPPGPulseBleDevice_getBrainStateAlgorithm()
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle?singleBrainPulseBle->getBrainStateAlgorithm():-1;
#else
    return -1;
#endif
}




int SingleBrainPPGPulseBleDevice_setProcessedPpgFilter(int bandpassEnabled, double lowHz, double highHz,
                                                       int order, double stopbandDb, int smoothingEnabled,
                                                       int windowMs)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle
               ? singleBrainPulseBle->setProcessedPpgFilter(bandpassEnabled, lowHz, highHz, order, stopbandDb,
                                                            smoothingEnabled, windowMs)
               : 0;
#else
    return -1;
#endif
}




int SingleBrainPPGPulseBleDevice_getPpgHrvResult(PPG_HRV_RESULT *out, int *rr,
                                                 int rrCapacity, double *frequency, double *power,
                                                 int spectrumCapacity, int *histogramX, int *histogramY,
                                                 int histogramCapacity)
{
    return singleBrainPulseBle
               ? singleBrainPulseBle->getPpgHrvResult(out, rr, rrCapacity, frequency, power,
                                                      spectrumCapacity, histogramX, histogramY,
                                                      histogramCapacity)
               : 0;
}


int SingleBrainPPGPulseBleDevice_getPpgAnalysisSampleRate()
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getPpgAnalysisSampleRate() : 0;
#else
    return -1;
#endif
}

float SingleBrainPPGPulseBleDevice_getPpgAnalysisQuality()
{
    return singleBrainPulseBle ? singleBrainPulseBle->getPpgAnalysisQuality() : -1.0f;
}

int SingleBrainPPGPulseBleDevice_getPpgRR(int *rr, int capacity)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getPpgRR(rr, capacity) : 0;
#else
    return -1;
#endif 
}



int SingleBrainPPGPulseBleDevice_getProcessedPpg(double *ppg, int capacity)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getProcessedPpg(ppg, capacity) : 0;
#else
    return -1;
#endif
}


int SingleBrainPPGPulseBleDevice_getProcessedPpgFiducials(int *on, int *sp, int *dn, int *dp, int *off,
                                                          int capacity)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getProcessedPpgFiducials(on, sp, dn, dp, off, capacity)
                               : 0;
#else
    return -1;
#endif
}

int SingleBrainPPGPulseBleDevice_getBestPpgApgIndices(double* res)
{
    if (!res) return 0;
    std::fill_n(res,14,0.0);
    return singleBrainPulseBle
               ? singleBrainPulseBle->getBestPpgApgIndices(res)
               : 0;
}

int SingleBrainPPGPulseBleDevice_getBestPpgSingleBeat(double *ppg, double *vpg, double *apg, int capacity,
                                                      int *fiducials, float *quality)
{
    return singleBrainPulseBle
               ? singleBrainPulseBle->getBestPpgSingleBeat(ppg, vpg, apg, capacity, fiducials, quality)
               : 0;
}

int SingleBrainPPGPulseBleDevice_getBestPpgStatistics(double *mean, double *median, double *stddev,
                                                      double *p25, double *p75, double *iqr, double *skew,
                                                      double *kurtosis, double *mad, int capacity,
                                                      float *quality)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle
               ? singleBrainPulseBle->getBestPpgStatistics(mean, median, stddev, p25, p75, iqr, skew,
                                                           kurtosis, mad, capacity, quality)
               : 0;
#else
    return -1;
#endif
}

int SingleBrainPPGPulseBleDevice_getBestPpgStatisticName(int index, char *name, int capacity)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getBestPpgStatisticName(index, name, capacity) : 0;
#else
    return -1;
#endif
}

void SingleBrainPPGPulseBleDevice_Init()
{
    singleBrainPulseBle = new SingleBrainPulseBle();
}

void SingleBrainPPGPulseBleDevice_TransData(unsigned char* data, int dataLen, double* PPGWave, double* APPGWave, double* EEGWave, double* p)
{
    singleBrainPulseBle->SingleEPGDevice_TransByteData(data, dataLen, PPGWave, APPGWave, EEGWave, p);
}

void SingleBrainPPGPulseBleDevice_TransData2(unsigned char* data, int dataLen, double* PPGWave, double* APPGWave, double* EEGWave, double* tempWave, double* index)
{
    singleBrainPulseBle->SingleEPGDevice_TransByteData2(data, dataLen, PPGWave, APPGWave, EEGWave, tempWave, index);
}

void SingleBrainPPGPulseBleDevice_TransData_File(unsigned char* data, int dataLen, double* IR_PPGWave, double* Red_PPGWave, double* EEGWave) {
    singleBrainPulseBle->SingleEPGDevice_TransByteData(data, dataLen, IR_PPGWave, Red_PPGWave, EEGWave);
}



void SingleBrainPPGPulseBleDevice_SetUserInfo(int age, int sex)
{
    if (!(singleBrainPulseBle ? singleBrainPulseBle->setPpgUserInfo(age, sex) : 0)) return;
    singleBrainPulseBle->SetUserInfo(age, sex);
}


int SingleBrainPPGPulseBleDevice_setAttentionAlgorithm(int mode)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->setAttentionAlgorithm(mode) : 0;
#else
    return -1;
#endif
}



int SingleBrainPPGPulseBleDevice_setRelaxationAlgorithm(int mode)
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->setRelaxationAlgorithm(mode) : 0;
#else
    return -1;
#endif
}

int SingleBrainPPGPulseBleDevice_getRelaxationAlgorithm()
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getRelaxationAlgorithm() : -1;
#else
    return -1;
#endif
}

int SingleBrainPPGPulseBleDevice_getAttentionAlgorithm()
{
#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getAttentionAlgorithm() : -1;
#else
    return -1;
#endif
}



void SingleBrainPPGPulseBleDevice_setStart()
{
    singleBrainPulseBle->setStart();
}
void SingleBrainPPGPulseBleDevice_setWaveShow(int b)
{
    singleBrainPulseBle->setWaveShowType(b);
}
int SingleBrainPPGPulseBleDevice_setPPGOutputLowPass(int enabled, float cutoffHz)
{
    return singleBrainPulseBle && singleBrainPulseBle->setOutputPpgLowPass(enabled != 0, cutoffHz) ? 1 : 0;
}
int SingleBrainPPGPulseBleDevice_setPPGOutputHighPass(int enabled, float cutoffHz)
{
    return singleBrainPulseBle && singleBrainPulseBle->setOutputPpgHighPass(enabled != 0, cutoffHz) ? 1 : 0;
}
int SingleBrainPPGPulseBleDevice_setEEGOutputBandPass(int enabled, float lowHz, float highHz)
{
    return singleBrainPulseBle && singleBrainPulseBle->setOutputEegBandPass(enabled != 0, lowHz, highHz) ? 1 : 0;
}
void SingleBrainPPGPulseBleDevice_GetBloodPressure(unsigned char* bp)
{
    singleBrainPulseBle->getBP(bp);
}
void SingleBrainPPGPulseBleDevice_getRealTimeIndex(double* realtimeIndex)
{
    singleBrainPulseBle->getPPGRealTimeIndex(realtimeIndex);
}

void SingleBrainPPGPulseBleDevice_getBrainIndex(double* energyIndex, double* brainIndex)
{
    singleBrainPulseBle->getEEGIndex(energyIndex, brainIndex);
}

void SingleBrainPPGPulseBleDevice_Close()
{
    delete singleBrainPulseBle;
    singleBrainPulseBle = nullptr;
}
#endif
