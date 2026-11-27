#pragma once
#include "xyshare/core/SignalDefinitions.h"
#include "xyshare/algorithms/filter/ButtorWorthFilter.h"
#include "xyshare/third_party/iir/Butterworth.h"

class RealTimeAPPGGenerate
{
public:
	RealTimeAPPGGenerate(int SampleRate);
	~RealTimeAPPGGenerate();
	void initial_ppg_diff_lp(double cutoff);
	void initial_appg_diff_lp(double cutoff);
	float getAPPG(float raw_ppg);
private:
	int sampleRate;
	Iir::Butterworth::LowPass<3>lp_diff,lp_a_diff;
	double lastdata1 = 0; double lastdata2 = 0;
	double filter_diff = 0;
};

