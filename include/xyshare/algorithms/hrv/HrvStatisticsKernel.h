#pragma once
#include <math.h>
#include <vector>
#include <cmath>
#include <numeric>
#include <algorithm>
#include "xyshare/algorithms/hrv/HRVIndex.h"

class ComputeHRV
{
public:
	ComputeHRV(int SampleRate);
	~ComputeHRV();
	void InitHrvParameter(void);

	void SetUserInfo(int age, int sex);
	void SetAgeScoringWeight(double weight) { ageScoringWeight = std::clamp(weight, 0.0, 1.0); }
	void StartCompute(std::vector<int> p_data_buf);
	void ComputeHRV_RR(std::vector<int> rr);
	void PreProRR(std::vector<int> p_data_buf);
	void PreProRRforfftSpectrum();
	void Compute_FrequecyIndex();
	void Compute_TimeIndex();
	void fit_rr();
	void ResampleRR();
	void PreprocessResampleRR();
	void Compute_FFTSpectrum();
	
	double Cal_TpScore(double tp, int age, int gender);
	double Cal_MsiScore(double ratio, int age, int gender);
	double CalSdnnScore(double sdnn, int age, int gender);
	double CalPsiScore(double psi, int age, int gender);
	double CalLfScore(double lf, int age, int gender);
	double CalHfScore(double hf, int age, int gender);
	double CalHrtstate(double mean_hrt, int age, int gender);
	double Cal_TotolScore(double psiscore, double sdnnscore, double msiscore);
	double Cal_ANSBalance(double lfnorm, int age, int gender);
	double Cacul_Emotion(double lfhf);

	
	void Cal_MPIndex();
	void Cal_HistogramData(int* HistogramXData, int* HistogramYData, int IntervalNum);
	//int Cal_HRV_RRInterval(int* RR);
	void Cal_HRV_RRInterval();
	void ComputeNonLinearIndex();
	HRVIndex getResult();
	int getRandNum(int fromNum, int toNum);
	std::vector<int>p_data_buf_prepro;
	std::vector<double>rr_fit_buf;
	std::vector<int>p_data_buf_prepro_freq;
	std::vector <double>Resample_rr_buf;
	std::vector<int>rrInterval;
private:
	friend class HrvPreprocessing;
	friend class HrvTimeDomain;
	friend class HrvFrequencyDomain;
	friend class HrvMentalPressure;
	friend class HrvNonlinear;

	double Cacul_Psi(const std::vector<int>& rr_buf, int rr_len);
	double Cacul_Apen(int rr_len, const std::vector<int>& rr_buf);
	int cal_fft_len(int len);

	double* HrvParameters;
	int SampleRate,age,gender;
	double ageScoringWeight = 1.0;
	HRVIndex hrvIndex;
	
};

