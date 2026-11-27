#include "xyshare/algorithms/ppg/PPGPulsePro.h"
#include "xyshare/algorithms/quality/ppg/PpgSigQuality.h"
#include "xyshare/algorithms/quality/ppg/PpgQualityWindow.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <cstring>
#include "xyshare/algorithms/ppg/ApgIndices.h"
namespace {
int selectBestPulse(const ppg::AnalysisResult& result);
bool computeBestApg(const ppg::AnalysisResult& result, int age, int* feats, double* amps, double* res);
}
int PPGPulsePro::getAnalyzedWave(double* ppgWave, double* vpgWave,
	                                              double* apgWave, int capacity) const
{
	const ppg::AnalysisResult* result = latestAnalysis();
	if (!result || !ppgWave || !vpgWave || !apgWave || capacity <= 0) return 0;
	const int count = static_cast<int>(result->sig.ppg.size());
	if (capacity < count) return -count;
	std::copy(result->sig.ppg.begin(), result->sig.ppg.end(), ppgWave);
	std::copy(result->sig.vpg.begin(), result->sig.vpg.end(), vpgWave);
	std::copy(result->sig.apg.begin(), result->sig.apg.end(), apgWave);
	return count;
}

int PPGPulsePro::getAnalyzedFiducials(int* onset, int* peak,
	                                                   int* notch, int capacity) const
{
	const ppg::AnalysisResult* result = latestAnalysis();
	if (!result || !onset || !peak || !notch || capacity <= 0) return 0;
	const int count = static_cast<int>(std::min(result->fp.on.size(),
		std::min(result->fp.sp.size(), result->fp.dn.size())));
	if (capacity < count) return -count;
	std::copy_n(result->fp.on.begin(), count, onset);
	std::copy_n(result->fp.sp.begin(), count, peak);
	std::copy_n(result->fp.dn.begin(), count, notch);
	return count;
}

int PPGPulsePro::getAnalyzedExtendedFiducials(
	int* dp, int* off, int* u, int* v, int* w,
	int* a, int* b, int* c, int* d, int* e, int* f, int capacity) const
{
	const ppg::AnalysisResult* result = latestAnalysis();
	if (!result || !dp || !off || !u || !v || !w || !a || !b || !c || !d || !e || !f || capacity <= 0)
		return 0;
	const ppg::Fiducials& fp = result->fp;
	const int count = static_cast<int>(fp.sp.size());
	if (capacity < count) return -count;
	const auto copy = [count](const std::vector<int>& source, int* target) {
		for (int i = 0; i < count; ++i)
			target[i] = i < static_cast<int>(source.size()) ? source[i] : -1;
	};
	copy(fp.dp, dp); copy(fp.off, off);
	copy(fp.u, u); copy(fp.v, v); copy(fp.w, w);
	copy(fp.a, a); copy(fp.b, b); copy(fp.c, c); copy(fp.d, d); copy(fp.e, e); copy(fp.f, f);
	return count;
}

int PPGPulsePro::getBestPpgSingleBeat(double* ppgWave, double* vpgWave,
	double* apgWave, int capacity, int* fiducials, float* quality) const
{
	const ppg::AnalysisResult* result = bestAnalysis();
	if (!result || !ppgWave || !vpgWave || !apgWave || !fiducials)
		return 0;
	const ppg::PpgSignals& sig = result->sig;
	const ppg::Fiducials& fp = result->fp;
	const int signalCount = static_cast<int>(sig.ppg.size());
	if (signalCount == 0 || sig.vpg.size() != sig.ppg.size() || sig.apg.size() != sig.ppg.size())
		return 0;
	const std::vector<int>* points[14] = {
		&fp.on, &fp.sp, &fp.dn, &fp.dp, &fp.off, &fp.u, &fp.v, &fp.w,
		&fp.a, &fp.b, &fp.c, &fp.d, &fp.e, &fp.f
	};
	const int selected = selectBestPulse(*result);
	if (selected < 0) return 0;
	const int start = fp.on[selected], end = fp.off[selected];
	const int count = end - start + 1;
	if (capacity < count) return -count;
	std::copy_n(sig.ppg.begin() + start, count, ppgWave);
	std::copy_n(sig.vpg.begin() + start, count, vpgWave);
	std::copy_n(sig.apg.begin() + start, count, apgWave);
	for (int k = 0; k < 14; ++k) {
		const int absolute = selected < static_cast<int>(points[k]->size()) ?
			(*points[k])[selected] : -1;
		fiducials[k] = absolute >= start && absolute <= end ? absolute - start : -1;
	}
	fiducials[0] = 0;
	fiducials[4] = count - 1;
	if (quality) *quality = bestQuality();
	return count;
}

int PPGPulsePro::getBestPpgStatistics(double* mean, double* median,
	  double* stddev, double* p25, double* p75, double* iqr, double* skew,
	  double* kurtosis, double* mad, int capacity, float* quality) const
{
	const ppg::AnalysisResult* result = bestAnalysis();
	if (!result || !quality) return 0;
	const ppg::BmResult& bm = result->bm;
	const int count = static_cast<int>(bm.names.size());
	if (count == 0 || bm.mean.size() < static_cast<size_t>(count) ||
		bm.median.size() < static_cast<size_t>(count) ||
		bm.stdv.size() < static_cast<size_t>(count) ||
		bm.p25.size() < static_cast<size_t>(count) ||
		bm.p75.size() < static_cast<size_t>(count) ||
		bm.iqr.size() < static_cast<size_t>(count) ||
		bm.skew.size() < static_cast<size_t>(count) ||
		bm.kurtosis.size() < static_cast<size_t>(count) ||
		bm.madv.size() < static_cast<size_t>(count)) return 0;
	if (capacity < count) return -count;
	if (!mean || !median || !stddev || !p25 || !p75 || !iqr || !skew || !kurtosis || !mad) return 0;
	std::copy_n(bm.mean.begin(), count, mean);
	std::copy_n(bm.median.begin(), count, median);
	std::copy_n(bm.stdv.begin(), count, stddev);
	std::copy_n(bm.p25.begin(), count, p25);
	std::copy_n(bm.p75.begin(), count, p75);
	std::copy_n(bm.iqr.begin(), count, iqr);
	std::copy_n(bm.skew.begin(), count, skew);
	std::copy_n(bm.kurtosis.begin(), count, kurtosis);
	std::copy_n(bm.madv.begin(), count, mad);
	*quality = bestQuality();
	return count;
}

int PPGPulsePro::getBestPpgStatisticName(int index, char* name, int capacity) const
{
	const ppg::AnalysisResult* result = bestAnalysis();
	if (!result || index < 0 || index >= static_cast<int>(result->bm.names.size())) return 0;
	const std::string& value = result->bm.names[index];
	const int needed = static_cast<int>(value.size()) + 1;
	if (!name || capacity < needed) return -needed;
	std::memcpy(name, value.c_str(), needed);
	return needed;
}

void PPGPulsePro::getAPPGIndex_New(double* p, double* a, double* v,
    int* feats, double* amps, double* res, int age) const
{
    const int window = sample_rate_ * 10;
    if (!p || !a || !v || !feats || !amps || !res || window <= 0) return;
    std::fill_n(p, window, 0.0); std::fill_n(a, window, 0.0); std::fill_n(v, window, 0.0);
    std::fill_n(feats, 5, 0); std::fill_n(amps, 5, 0.0); std::fill_n(res, 14, 0.0);
    // 复用形态统计/单搏接口缓存的最佳质量 10 秒分析结果，不再重新评分、滤波或定位。
    const ppg::AnalysisResult* result = bestAnalysis();
    if (!result || result->sig.ppg.size() != static_cast<size_t>(window) ||
        result->sig.vpg.size() != result->sig.ppg.size() || result->sig.apg.size() != result->sig.ppg.size()) return;
    const auto& sig = result->sig;
    std::copy(sig.ppg.begin(), sig.ppg.end(), p);
    std::copy(sig.apg.begin(), sig.apg.end(), a);
    std::copy(sig.vpg.begin(), sig.vpg.end(), v);
    computeBestApg(*result, age >= 0 ? age : user_age_, feats, amps, res);
}
namespace {
bool computeBestApg(const ppg::AnalysisResult& result, int age, int* feats, double* amps, double* res)
{
    const auto& sig = result.sig;
    // 与 getBestPpgSingleBeat 选择同一个代表心搏，下标仍相对于整个 10 秒窗口。
    const int beat = selectBestPulse(result);
    if (beat < 0) return false;
    const auto& fp = result.fp;
    const int start = fp.on[beat], end = fp.off[beat];
    const std::vector<int>* apgPoints[] = {&fp.a, &fp.b, &fp.c, &fp.d, &fp.e};
    int positions[5] = {};
    double amplitudes[5] = {};
    for (int i = 0; i < 5; ++i) {
        if (beat >= static_cast<int>(apgPoints[i]->size())) return false;
        const int point = (*apgPoints[i])[beat];
        if (point < start || point > end || !std::isfinite(sig.apg[point])) return false;
        positions[i] = point; amplitudes[i] = sig.apg[point];
    }
    // K 使用相同完整单搏的滤波 PPG（含起止点），对应页面实际显示的波形。
    double low = sig.ppg[start], high = low, mean = 0.0;
    for (int i = start; i <= end; ++i) {
        const double value = sig.ppg[i];
        if (!std::isfinite(value)) return false;
        low = std::min(low, value); high = std::max(high, value);
        mean += (value - mean) / (i - start + 1);
    }
    const double range = high - low;
    const double k = range > 1e-12 ? (mean - low) / range / 2.0 : 0.0;
    double indices[14] = {};
    if (!ppg::computeApgIndices(amplitudes, k, age, indices)) return false;
    std::copy_n(positions, 5, feats); std::copy_n(amplitudes, 5, amps); std::copy_n(indices, 14, res);
    return true;
}
}
int PPGPulsePro::getBestPpgApgIndices(double* res) const
{
    if (!res) return 0;
    std::fill_n(res, 14, 0.0);
    const auto* result = bestAnalysis();
    if (!result || result->sig.ppg.size() != static_cast<size_t>(sample_rate_)*10 ||
        result->sig.vpg.size() != result->sig.ppg.size() || result->sig.apg.size() != result->sig.ppg.size()) return 0;
    int positions[5]{}; double amplitudes[5]{};
    return computeBestApg(*result, user_age_, positions, amplitudes, res) ? 1 : 0;
}
namespace {
// 两个输出接口共用代表心搏：优先完整 APG a-e，再按全部标志点完整度、窗口中心距离选择。
int selectBestPulse(const ppg::AnalysisResult& result)
{
    const auto& sig = result.sig;
    const auto& fp = result.fp;
    const int count = static_cast<int>(sig.ppg.size());
    if (count == 0 || sig.vpg.size() != sig.ppg.size() || sig.apg.size() != sig.ppg.size() ||
        !std::isfinite(sig.fs) || sig.fs <= 0) return -1;
    const std::vector<int>* points[] = {&fp.dn, &fp.dp, &fp.u, &fp.v, &fp.w,
        &fp.a, &fp.b, &fp.c, &fp.d, &fp.e, &fp.f};
    int selected = -1, bestScore = -1, bestDistance = count;
    const int beats = static_cast<int>(std::min(fp.on.size(), std::min(fp.sp.size(), fp.off.size())));
    for (int i = 0; i < beats; ++i) {
        const int first = fp.on[i], last = fp.off[i], peak = fp.sp[i];
        if (first < 0 || last >= count || last <= first + 2 || peak <= first || peak >= last) continue;
        const double seconds = (last - first) / sig.fs;
        if (seconds < 0.25 || seconds > 2.5) continue;
        int score = 0;
        for (const auto* point : points)
            if (i < static_cast<int>(point->size()) && (*point)[i] >= first && (*point)[i] <= last) ++score;
        bool completeApg = true;
        for (int k = 5; k <= 9; ++k) {
            const int point = i < static_cast<int>(points[k]->size()) ? (*points[k])[i] : -1;
            if (point < first || point > last ||
                !std::isfinite(sig.apg[point])) { completeApg = false; break; }
        }
        if (completeApg) score += 100;
        const int distance = std::abs(first + last - count);
        if (score > bestScore || (score == bestScore && distance < bestDistance)) {
            selected = i; bestScore = score; bestDistance = distance;
        }
    }
    return selected;
}
}

PPGPulsePro::PPGPulsePro(int sampleRate, int featureIntervalSeconds)
    : sample_rate_(500), feature_interval_seconds_(5)
{
    setSampleRate(sampleRate);
    processed_smoothing_ = sample_rate_ >= 75; // 保持低采样率设备原有默认行为。
    setFeatureIntervalSeconds(featureIntervalSeconds);
}

bool PPGPulsePro::setSampleRate(int sampleRate)
{
    // ppgalg 的默认通带上限为 12 Hz，采样率须满足奈奎斯特条件。
    if (sampleRate <= 24 || sampleRate > 10000 || processed_high_hz_ >= sampleRate / 2.0) return false;
    sample_rate_ = sampleRate;
    reset();
    return true;
}

bool PPGPulsePro::setFeatureIntervalSeconds(int seconds)
{
    if (seconds < 1 || seconds > 3600) return false;
    feature_interval_seconds_ = seconds;
    return true;
}

void PPGPulsePro::reset()
{
    total_samples_ = segment_samples_ = segment_id_ = 0;
    last_peak_ = -1;
    latest_quality_ = best_quality_ = -1.0f;
    has_latest_ = best_analysis_ready_ = processed_dirty_ = false;
    window_.clear(); window_head_=0; processed_wave_.clear(); best_window_.clear();
    raw_wave_.clear();
    latest_analysis_ = ppg::AnalysisResult{};
    best_analysis_ = ppg::AnalysisResult{};
    onsets_.clear(); peaks_.clear(); peak_segments_.clear(); onset_values_.clear(); peak_values_.clear();
    processed_fiducials_.clear();
    window_.reserve(static_cast<size_t>(sample_rate_) * 10);
}

void PPGPulsePro::input(double sample, bool valid)
{
    if (!valid || !std::isfinite(sample)) {
        // 保留全程历史，但中断当前连续段，避免跨脱落区间构造脉搏间期。
        ++total_samples_;
        processed_wave_.push_back(std::numeric_limits<double>::quiet_NaN());
        raw_wave_.push_back(std::numeric_limits<double>::quiet_NaN());
        if (segment_samples_ != 0) ++segment_id_;
        window_.clear(); window_head_=0; segment_samples_ = 0; last_peak_ = -1;
        latest_quality_ = -1.0f; has_latest_ = false;
        processed_dirty_ = true;
        return;
    }
    ++total_samples_; ++segment_samples_;
    // 窗口仅供实时质量、RR及最佳段分析；全程显示在查询时独立统一处理。
    raw_wave_.push_back(sample);
    processed_wave_.push_back(sample);
    processed_dirty_ = true;
    const size_t length = static_cast<size_t>(sample_rate_) * 10;
    if(window_.size()<length)window_.push_back(sample);
    else {window_[window_head_]=sample;window_head_=(window_head_+1)%length;}
    if (window_.size() != length) return;
    if (segment_samples_ % sample_rate_ == 0) analyzeQuality();
    if ((segment_samples_ - static_cast<long long>(length)) %
        (static_cast<long long>(feature_interval_seconds_) * sample_rate_) == 0) analyzeFeatures();
}

std::vector<double> PPGPulsePro::windowSnapshot() const
{
    if(window_head_==0)return window_;
    std::vector<double> ordered;ordered.reserve(window_.size());
    ordered.insert(ordered.end(),window_.begin()+window_head_,window_.end());
    ordered.insert(ordered.end(),window_.begin(),window_.begin()+window_head_);
    return ordered;
}

void PPGPulsePro::analyzeQuality()
{
    try {
        const auto ordered=windowSnapshot();
        latest_quality_ = ppgsigquality::scoreLatest10Seconds(ordered, sample_rate_);
        if (latest_quality_ >= 0.0f && latest_quality_ > best_quality_) {
            best_quality_ = latest_quality_;
            best_window_ = ordered; // 统计量在读取时计算，采样阶段不重复运行重型流水线。
            best_analysis_ready_ = false;
        }
    } catch (...) { latest_quality_ = -1.0f; }
}

void PPGPulsePro::analyzeFeatures()
{
    try {
        ppg::AnalysisResult result = ppg::run_pipeline(windowSnapshot(), sample_rate_);
        if (result.sig.ppg.size() != window_.size() || result.fp.nPulses < 2) return;
        latest_analysis_ = std::move(result);
        has_latest_ = true;
        const long long start = total_samples_ - static_cast<long long>(window_.size());
        for (size_t i = 0; i < latest_analysis_.fp.sp.size(); ++i) {
            const int peak = latest_analysis_.fp.sp[i];
            if (peak < 0 || peak >= static_cast<int>(window_.size())) continue;
            const long long absolute = start + peak;
            if (absolute <= last_peak_) continue;
            const int onset = i < latest_analysis_.fp.on.size() ? latest_analysis_.fp.on[i] : -1;
            peaks_.push_back(static_cast<int>(absolute));
            peak_segments_.push_back(segment_id_);
            onsets_.push_back(onset >= 0 ? static_cast<int>(start + onset) : -1);
            peak_values_.push_back(static_cast<float>(latest_analysis_.sig.ppg[peak]));
            onset_values_.push_back(onset >= 0 && onset < static_cast<int>(window_.size())
                ? static_cast<float>(latest_analysis_.sig.ppg[onset]) : 0.0f);
            last_peak_ = absolute;
        }
    } catch (...) { /* 单个异常窗口不阻断设备解码。 */ }
}

const ppg::AnalysisResult* PPGPulsePro::latestAnalysis() const
{
    return has_latest_ ? &latest_analysis_ : nullptr;
}

bool PPGPulsePro::setProcessedFilter(int bandpassEnabled, double lowHz, double highHz,
    int order, double stopbandDb, int smoothingEnabled, int windowMs)
{
    // 即使停用也校验参数；整组通过后再提交，失败时保留旧配置和缓存。
    if ((bandpassEnabled != 0 && bandpassEnabled != 1) ||
        (smoothingEnabled != 0 && smoothingEnabled != 1) ||
        !std::isfinite(lowHz) || !std::isfinite(highHz) || !std::isfinite(stopbandDb) ||
        lowHz <= 0 || lowHz >= highHz || highHz >= sample_rate_ / 2.0 ||
        order < 1 || order > 8 || stopbandDb < 1 || stopbandDb > 100 ||
        windowMs < 1 || windowMs > 2000) return false;
    processed_bandpass_ = bandpassEnabled != 0;
    processed_smoothing_ = smoothingEnabled != 0;
    processed_low_hz_ = lowHz; processed_high_hz_ = highHz;
    processed_order_ = order; processed_stopband_db_ = stopbandDb;
    processed_window_ms_ = windowMs;
    processed_dirty_ = true; // 下次查询以全部原始历史重算；不拼接新旧配置。
    return true;
}

const std::vector<double>& PPGPulsePro::processedWave()
{
    if (!processed_dirty_) return processed_wave_;
    // 不复用十秒滑窗输出：每段从头到尾一次滤波，特征在同一波形上重新提取。
    // 采用全程输出配置；默认与ppgalg流水线一致，不计算未使用的形态统计。
    std::vector<double> wave = raw_wave_;
    std::vector<std::array<int,5>> points;
    size_t begin = 0;
    while (begin < raw_wave_.size()) {
        if (!std::isfinite(raw_wave_[begin])) { ++begin; continue; }
        size_t end = begin + 1;
        while (end < raw_wave_.size() && std::isfinite(raw_wave_[end])) ++end;
        try {
            std::vector<double> segment(raw_wave_.begin() + begin, raw_wave_.begin() + end);
            ppg::AnalysisResult analysis;
            analysis.sig = ppg::preprocess_configured(segment, sample_rate_, processed_bandpass_,
                processed_low_hz_, processed_high_hz_, processed_order_, processed_stopband_db_,
                processed_smoothing_, processed_window_ms_);
            if (analysis.sig.ppg.size() == segment.size() &&
                std::all_of(analysis.sig.ppg.begin(), analysis.sig.ppg.end(),
                    [](double value) { return std::isfinite(value); })) {
                std::copy(analysis.sig.ppg.begin(), analysis.sig.ppg.end(), wave.begin() + begin);
                // 极短段不强行生成心搏。特征失败不影响已经成功得到的连续波形。
                if (segment.size() >= static_cast<size_t>(sample_rate_) * 2) {
                    analysis.fp = ppg::analyze_fiducials(analysis.sig);
                    appendProcessedFiducials(analysis, static_cast<long long>(begin), points);
                }
            }
        } catch (...) {
            // 滤波失败保留整段原始值；特征失败保留整段滤波值，不做窗间拼接。
        }
        begin = end;
    }
    processed_wave_.swap(wave);
    processed_fiducials_.swap(points);
    processed_dirty_ = false;
    return processed_wave_;
}

void PPGPulsePro::appendProcessedFiducials(const ppg::AnalysisResult& analysis,long long start,
    std::vector<std::array<int,5>>& output) const
{
    // 坐标仅平移到全程时间轴，不修改实时RR序列，也不混合其它窗口的标志点。
    const auto absolute=[&](const std::vector<int>& positions,size_t i){
        if(i>=positions.size()||positions[i]<0||positions[i]>=static_cast<int>(analysis.sig.ppg.size()))return -1;
        const long long p=start+positions[i];
        return p>=0&&p<=std::numeric_limits<int>::max()?static_cast<int>(p):-1;
    };
    for(size_t i=0;i<analysis.fp.sp.size();++i){
        const int peak=absolute(analysis.fp.sp,i);if(peak<0)continue;
        const std::array<int,5> row{absolute(analysis.fp.on,i),peak,absolute(analysis.fp.dn,i),absolute(analysis.fp.dp,i),absolute(analysis.fp.off,i)};
        if (!output.empty() && peak <= output.back()[1]) continue;
        output.push_back(row);
    }
}

int PPGPulsePro::getProcessedFiducials(int* on,int* sp,int* dn,int* dp,int* off,int capacity)
{
    processedWave(); // 同一输入状态下，波形查询与特征查询使用同一缓存；不重复计算。
    if(processed_fiducials_.size()>static_cast<size_t>(std::numeric_limits<int>::max()))return 0;
    const int count=static_cast<int>(processed_fiducials_.size());if(!count)return 0;
    if(capacity<count||!on||!sp||!dn||!dp||!off)return -count;
    int* outputs[]{on,sp,dn,dp,off};
    for(int i=0;i<count;++i)for(int column=0;column<5;++column)outputs[column][i]=processed_fiducials_[i][column];
    return count;
}

const ppg::AnalysisResult* PPGPulsePro::bestAnalysis() const
{
    if (best_window_.empty()) return nullptr;
    if (!best_analysis_ready_) {
        try {
            best_analysis_ = ppg::run_pipeline(best_window_, sample_rate_);
            best_analysis_ready_ = true;
        } catch (...) { return nullptr; }
    }
    return &best_analysis_;
}

std::vector<int> PPGPulsePro::rrMilliseconds() const
{
    std::vector<int> rr;
    for (size_t i = 1; i < onsets_.size(); ++i) {
        if (peak_segments_[i] != peak_segments_[i - 1]) continue;
        if (onsets_[i] < 0 || onsets_[i - 1] < 0) continue;
        const int ms = static_cast<int>((static_cast<long long>(onsets_[i]) - onsets_[i - 1]) * 1000 / sample_rate_);
        if (ms >= 300 && ms <= 2000) rr.push_back(ms);
    }
    return rr;
}
