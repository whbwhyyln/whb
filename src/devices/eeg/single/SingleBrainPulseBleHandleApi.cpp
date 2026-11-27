#include "xyshare/config/Config.h"
#if SingleBrainPulseBleDeviceLib
#include "xyshare/devices/eeg/single/SingleBrainPulseBleHandleApi.h"
#include "xyshare/devices/eeg/single/SingleBrainPulseBle.h"
#include <algorithm>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <limits>
namespace {
std::mutex deviceMutex;
std::unordered_map<SingleEegHandle, std::unique_ptr<SingleBrainPulseBle>> devices;
SingleEegHandle nextHandle = 1;
}
SingleEegHandle SingleEeg_Create(void)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        if (nextHandle == 0) return 0;
        auto device = std::make_unique<SingleBrainPulseBle>();
        const auto handle = nextHandle++;
        devices.emplace(handle, std::move(device));
        return handle;
    } catch (...) { return 0; }
}
int SingleEeg_Destroy(SingleEegHandle handle)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        return static_cast<int>(devices.erase(handle));
    } catch (...) { return 0; }
}

int SingleEeg_setEegOcularRemoval(SingleEegHandle handle, int enabled)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle?singleBrainPulseBle->setEegOcularRemoval(enabled):0;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_getEegOcularRemoval(SingleEegHandle handle)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle?singleBrainPulseBle->getEegOcularRemoval():-1;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_getProcessedEeg(SingleEegHandle handle, double* output, int capacity)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

    return singleBrainPulseBle?singleBrainPulseBle->getProcessedEeg(output,capacity):-1;

    } catch (...) { return -4; }
}

int SingleEeg_getEegOcularIntervals(SingleEegHandle handle, int* starts, int* ends, int capacity)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle?singleBrainPulseBle->getEegOcularIntervals(starts,ends,capacity):-1;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_setBrainStateAlgorithm(SingleEegHandle handle, int mode)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle?singleBrainPulseBle->setBrainStateAlgorithm(mode):-1;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_getBrainStateAlgorithm(SingleEegHandle handle)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle?singleBrainPulseBle->getBrainStateAlgorithm():-1;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

void SingleEeg_TransData(SingleEegHandle handle, unsigned char* data, int dataLen, double* PPGWave, double* APPGWave, double* EEGWave, double* p)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return;
        auto* singleBrainPulseBle = entry->second.get();
        if (!data || !PPGWave || !APPGWave || !EEGWave || !p) return;

    singleBrainPulseBle->SingleEPGDevice_TransByteData(data, dataLen, PPGWave, APPGWave, EEGWave, p);

    } catch (...) { return; }
}

void SingleEeg_TransData2(SingleEegHandle handle, unsigned char* data, int dataLen, double* PPGWave, double* APPGWave, double* EEGWave, double* tempWave, double* index)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return;
        auto* singleBrainPulseBle = entry->second.get();
        if (!data || !PPGWave || !APPGWave || !EEGWave || !tempWave || !index) return;

    singleBrainPulseBle->SingleEPGDevice_TransByteData2(data, dataLen, PPGWave, APPGWave, EEGWave, tempWave, index);

    } catch (...) { return; }
}

void SingleEeg_TransData_File(SingleEegHandle handle, unsigned char* data, int dataLen, double* IR_PPGWave, double* Red_PPGWave, double* EEGWave)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return;
        auto* singleBrainPulseBle = entry->second.get();
        if (!data || !IR_PPGWave || !Red_PPGWave || !EEGWave) return;

    singleBrainPulseBle->SingleEPGDevice_TransByteData(data, dataLen, IR_PPGWave, Red_PPGWave, EEGWave);

    } catch (...) { return; }
}

void SingleEeg_SetUserInfo(SingleEegHandle handle, int age, int sex)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return;
        auto* singleBrainPulseBle = entry->second.get();

    if (!(singleBrainPulseBle ? singleBrainPulseBle->setPpgUserInfo(age, sex) : 0)) return;
    singleBrainPulseBle->SetUserInfo(age, sex);

    } catch (...) { return; }
}

void SingleEeg_setStart(SingleEegHandle handle)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return;
        auto* singleBrainPulseBle = entry->second.get();

    singleBrainPulseBle->setStart();

    } catch (...) { return; }
}

int SingleEeg_setAttentionAlgorithm(SingleEegHandle handle, int mode)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->setAttentionAlgorithm(mode) : 0;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_getAttentionAlgorithm(SingleEegHandle handle)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getAttentionAlgorithm() : -1;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_setRelaxationAlgorithm(SingleEegHandle handle, int mode)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->setRelaxationAlgorithm(mode) : 0;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_getRelaxationAlgorithm(SingleEegHandle handle)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getRelaxationAlgorithm() : -1;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

void SingleEeg_setWaveShow(SingleEegHandle handle, int b)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return;
        auto* singleBrainPulseBle = entry->second.get();

    singleBrainPulseBle->setWaveShowType(b);

    } catch (...) { return; }
}

int SingleEeg_setPPGOutputLowPass(SingleEegHandle handle, int enabled, float cutoffHz)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

    return singleBrainPulseBle && singleBrainPulseBle->setOutputPpgLowPass(enabled != 0, cutoffHz) ? 1 : 0;

    } catch (...) { return -4; }
}

int SingleEeg_setPPGOutputHighPass(SingleEegHandle handle, int enabled, float cutoffHz)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

    return singleBrainPulseBle && singleBrainPulseBle->setOutputPpgHighPass(enabled != 0, cutoffHz) ? 1 : 0;

    } catch (...) { return -4; }
}

int SingleEeg_setEEGOutputBandPass(SingleEegHandle handle, int enabled, float lowHz, float highHz)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

    return singleBrainPulseBle && singleBrainPulseBle->setOutputEegBandPass(enabled != 0, lowHz, highHz) ? 1 : 0;

    } catch (...) { return -4; }
}

void SingleEeg_GetBloodPressure(SingleEegHandle handle, unsigned char * bp)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return;
        auto* singleBrainPulseBle = entry->second.get();
        if (!bp) return;

    singleBrainPulseBle->getBP(bp);

    } catch (...) { return; }
}

void SingleEeg_getRealTimeIndex(SingleEegHandle handle, double* index)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return;
        auto* singleBrainPulseBle = entry->second.get();
        if (!index) return;

    singleBrainPulseBle->getPPGRealTimeIndex(index);

    } catch (...) { return; }
}

void SingleEeg_getBrainIndex(SingleEegHandle handle, double* energyIndex, double* brainIndex)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return;
        auto* singleBrainPulseBle = entry->second.get();
        if (!energyIndex || !brainIndex) return;

    singleBrainPulseBle->getEEGIndex(energyIndex, brainIndex);

    } catch (...) { return; }
}

int SingleEeg_getPpgHrvResult(SingleEegHandle handle, PPG_HRV_RESULT* out, int* rr, int rrCapacity, double* frequency, double* power, int spectrumCapacity, int* histogramX, int* histogramY, int histogramCapacity)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();
        if (!out || !rr || !frequency || !power || !histogramX || !histogramY) return -1;

    return singleBrainPulseBle
               ? singleBrainPulseBle->getPpgHrvResult(out, rr, rrCapacity, frequency, power,
                                                      spectrumCapacity, histogramX, histogramY,
                                                      histogramCapacity)
               : 0;

    } catch (...) { return -4; }
}

int SingleEeg_getBestPpgSingleBeat(SingleEegHandle handle, double* ppg, double* vpg, double* apg, int capacity, int* fiducials, float* quality)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();
        if (!ppg || !vpg || !apg || !fiducials) return -1;

    return singleBrainPulseBle
               ? singleBrainPulseBle->getBestPpgSingleBeat(ppg, vpg, apg, capacity, fiducials, quality)
               : 0;

    } catch (...) { return -4; }
}

int SingleEeg_getBestPpgApgIndices(SingleEegHandle handle, double* res)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();
        if (!res) return -1;

    if (!res) return 0;
    std::fill_n(res,14,0.0);
    return singleBrainPulseBle
               ? singleBrainPulseBle->getBestPpgApgIndices(res)
               : 0;

    } catch (...) { return -4; }
}

float SingleEeg_getPpgAnalysisQuality(SingleEegHandle handle)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

    return singleBrainPulseBle ? singleBrainPulseBle->getPpgAnalysisQuality() : -1.0f;

    } catch (...) { return -4; }
}

int SingleEeg_setProcessedPpgFilter(SingleEegHandle handle, int bandpassEnabled, double lowHz, double highHz, int order, double stopbandDb, int smoothingEnabled, int windowMs)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle
               ? singleBrainPulseBle->setProcessedPpgFilter(bandpassEnabled, lowHz, highHz, order, stopbandDb,
                                                            smoothingEnabled, windowMs)
               : 0;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_getBestPpgStatistics(SingleEegHandle handle, double* mean, double* median, double* stddev, double* p25, double* p75, double* iqr, double* skew, double* kurtosis, double* mad, int capacity, float* quality)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();
        if (!mean || !median || !stddev || !p25 || !p75 || !iqr || !skew || !kurtosis || !mad) return -1;

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle
               ? singleBrainPulseBle->getBestPpgStatistics(mean, median, stddev, p25, p75, iqr, skew,
                                                           kurtosis, mad, capacity, quality)
               : 0;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_getBestPpgStatisticName(SingleEegHandle handle, int index, char* name, int capacity)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getBestPpgStatisticName(index, name, capacity) : 0;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_getPpgAnalysisSampleRate(SingleEegHandle handle)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getPpgAnalysisSampleRate() : 0;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_getPpgRR(SingleEegHandle handle, int* rr, int capacity)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getPpgRR(rr, capacity) : 0;
#else
    return -1;
#endif 

    } catch (...) { return -4; }
}

int SingleEeg_getProcessedPpg(SingleEegHandle handle, double* ppg, int capacity)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getProcessedPpg(ppg, capacity) : 0;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

int SingleEeg_getProcessedPpgFiducials(SingleEegHandle handle, int* on, int* sp, int* dn, int* dp, int* off, int capacity)
{
    try {
        std::lock_guard<std::mutex> lock(deviceMutex);
        const auto entry = devices.find(handle);
        if (entry == devices.end()) return -1;
        auto* singleBrainPulseBle = entry->second.get();

#if XYSHARE_PPG_INTERNAL_API
    return singleBrainPulseBle ? singleBrainPulseBle->getProcessedPpgFiducials(on, sp, dn, dp, off, capacity)
                               : 0;
#else
    return -1;
#endif

    } catch (...) { return -4; }
}

#endif