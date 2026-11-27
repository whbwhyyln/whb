#ifndef PPGPWA_H
#define PPGPWA_H

#include <vector>
#include <string>
#include <complex>
#include <map>

// Faithful C++ port of the pyPPG (v1.0.73, AGPL-3.0) processing pipeline:
//   preprocess -> beat detection (PPGdet) -> fiducial points -> biomarkers + statistics
// Ported for personal research use (see license note in README).
namespace ppg {

// ---------------- signal processing primitives ----------------
std::vector<double>  gradient(const std::vector<double>& x);
std::vector<double>  movavg(const std::vector<double>& x, int win);
std::vector<double>  blackman(int n);
std::vector<double>  detrend_constant(const std::vector<double>& x);
double               median(std::vector<double> v);
double               percentile(std::vector<double> v, double q);
double               mean(const std::vector<double>& v);
double               stddev_pop(const std::vector<double>& v);
double               skew_bc(const std::vector<double>& v);
double               kurtosis_bc(const std::vector<double>& v);
double               mad(const std::vector<double>& v);

// filters
// digital Chebyshev type-II bandpass (scipy.signal.cheby2 equivalent), returns b,a
void cheby2_bandpass(int order, double rs, double fL, double fH, double fs,
                     std::vector<double>& b, std::vector<double>& a);
// analog cheby2 bandpass numerator only (pyPPG def_bandpass uses filtfilt(b,1,x))
std::vector<double> cheby2_analog_bandpass_num(int order, double rs,
                                               double wl_rad, double wh_rad);
// zero-phase filtering (scipy.signal.filtfilt, method='pad', odd extension)
std::vector<double> filtfilt(const std::vector<double>& b,
                             const std::vector<double>& a,
                             const std::vector<double>& x);
// FFT-based resampling (scipy.signal.resample equivalent)
std::vector<double> resample(const std::vector<double>& x, int num);
// periodogram (scipy.signal.periodogram, detrend='constant', blackman window, onesided, density)
void periodogram(const std::vector<double>& x, double fs,
                 std::vector<double>& f, std::vector<double>& pxx);
// savitzky-golay 1st derivative, window 5 (pyPPG estimate_deriv)
std::vector<double> savitzky_golay_1st(const std::vector<double>& x);
// FIR least-squares (firls) via numerical least squares over specified bands
std::vector<double> firls(int numtaps, const std::vector<double>& bands,
                          const std::vector<double>& desired);

// scipy.signal.find_peaks-like peak detection
struct PeakInfo { std::vector<int> pos; std::vector<double> prom; };
PeakInfo find_peaks(const std::vector<double>& x, double distance = 0.0,
                    double prominence = 0.0);

// ---------------- pipeline ----------------
struct PpgSignals {
    double fs = 125.0;
    std::vector<double> raw;   // original signal
    std::vector<double> ppg;   // filtered
    std::vector<double> vpg;   // 1st deriv
    std::vector<double> apg;   // 2nd deriv
    std::vector<double> jpg;   // 3rd deriv
    std::vector<double> raw_time; // time axis (s)
};

struct Fiducials {
    std::vector<int> on, sp, dn, dp, off;
    std::vector<int> u, v, w, a, b, c, d, e, f, p1, p2;
    // 0=missing, 1=PPG peak, 2=VPG zero crossing, 3=APG f calibrated by median(f-dp).
    std::vector<unsigned char> dpSource;
    std::vector<float> dpConfidence; // 0..1, one entry per beat
    int nPulses = 0;
    double pulseRateBpm = 0.0;   // from median IBI of onsets
    double medianHr = 0.0;       // median HR from windows
};

// preprocess + fiducials + biomarkers in one call
struct BmResult {
    std::vector<std::string> names;      // biomarker names
    std::vector<double> mean, stdv, median, p25, p75, iqr, skew, kurtosis, madv;
    int nPulses = 0;
    double pulseRateBpm = 0.0;
};

// full pipeline
Fiducials    analyze_fiducials(const PpgSignals& s);
BmResult     analyze_biomarkers(const PpgSignals& s, const Fiducials& fp,
                                bool printNoMorePeaks = false);
// preprocess: filtering (bandpass + movavg) and derivatives (pyPPG Preprocess)
PpgSignals   preprocess(const std::vector<double>& raw, double fs,
                        bool filtering, double fL, double fH, int order,
                        int sm_win_ppg, int sm_win_vpg, int sm_win_apg, int sm_win_jpg);
// convenience: preprocess + analyze
struct AnalysisResult {
    PpgSignals sig;
    Fiducials fp;
    BmResult  bm;
};
AnalysisResult run_pipeline(const std::vector<double>& raw, double fs,
                            bool filtering = true,
                            double fL = 0.5000001, double fH = 12, int order = 4);

// ---------- helpers for fiducial detection internals ----------
struct BeatDetUp { double fl=30, fh=200, fl_hz, fh_hz; double deriv_threshold=75;
                   double upper_hr_thresh_prop=2.25, lower_hr_thresh_prop=0.5; double win_size=10; };
BeatDetUp beat_det_settings();

// exposed for unit-style verification
std::vector<int> detect_maxima(const std::vector<double>& sig, double percentile,
                               double hr_win);

} // namespace ppg

#endif
