#pragma once

#include "xyshare/algorithms/quality/ppg/PpgSigQuality.h"
#include <vector>

namespace ppgsigquality {

// Evaluate exactly the latest ten seconds using the research wristband algorithm.
// Returns false until a full window is available or when beat detection fails.
template <typename Sample>
bool assessLatest10Seconds(const std::vector<Sample>& samples, int sampleRate, Result& result)
{
    if (sampleRate <= 0 || samples.size() < static_cast<std::size_t>(sampleRate) * 10)
        return false;
    const std::size_t begin = samples.size() - static_cast<std::size_t>(sampleRate) * 10;
    std::vector<double> window(samples.begin() + begin, samples.end());
    try {
        Params params;
        params.samplingRate = sampleRate;
        Assessor assessor(params);
        result = assessor.assess(window);
        return result.status == "ok";
    } catch (...) {
        return false;
    }
}

template <typename Sample>
float scoreLatest10Seconds(const std::vector<Sample>& samples, int sampleRate)
{
    Result result;
    return assessLatest10Seconds(samples, sampleRate, result)
        ? static_cast<float>(result.scoreMean) : -1.0f;
}

} // namespace ppgsigquality
