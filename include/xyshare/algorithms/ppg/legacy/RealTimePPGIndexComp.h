#pragma once
#include "xyshare/core/SignalDefinitions.h"
#include <vector>
class RealTimePPGIndexComp
{
public:
	RealTimePPGIndexComp(int SampleRate, DeviceType DeviceType);
	~RealTimePPGIndexComp();
	float startSpoxCompute(float DC_IR, float DC_Red, float AC_IR, float AC_Red);
	float startHrCompute(int* IR_Peaks, int peak_size);
	float startPerfusionComp(float DC_IR, float AC_IR);

	float calculate_spo2(float* ir_data, float* red_data, int n);

	unsigned char chooseRate(unsigned char* rate);
	

private:
	int SampleRate;
	float hr, spox, perfusion;
	DeviceType deviceType;//设备类型，不同的设备计算血氧的公式不同
	unsigned char HR[12], temp_hr;
	float SpO2[12], temp_spo2;
	float pi[3];
};

