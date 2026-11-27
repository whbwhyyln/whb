#pragma once
#include "xyshare/core/SignalDefinitions.h"
#include "xyshare/third_party/iir/Butterworth.h"

class ButtorWorthFilter
{
public:
	ButtorWorthFilter(FilterType filterType);
	~ButtorWorthFilter();
	void initial(double low, double high, int SampleRate);
	double filter(double x);

private:
	FilterType filterType;
	Iir::Butterworth::LowPass<2> f_lp;
	Iir::Butterworth::HighPass<2> f_hp;
	Iir::Butterworth::BandStop<2> f_bs;
	Iir::Butterworth::BandPass<2> f_bp;
};

