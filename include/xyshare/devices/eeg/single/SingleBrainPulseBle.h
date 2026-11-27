#include "xyshare/algorithms/ppg/PpgHrvResult.h"
#pragma once
#include <vector>
#include "xyshare/third_party/iir/Butterworth.h"
#include "xyshare/algorithms/ppg/compatibility/PulseAnalysisBridge.h"
#include "xyshare/algorithms/ppg/legacy/LegacyOximetryProcessor.h"
#include "xyshare/algorithms/ppg/legacy/RealTimeAPPGGenerate.h"
#include "xyshare/algorithms/eeg/SingleEEGPro.h"
#include "xyshare/algorithms/hrv/PulseHrvCache.h"
#include "xyshare/algorithms/quality/ppg/PpgSigQuality.h"
#include "xyshare/algorithms/quality/ppg/PpgQualityWindow.h"
/*
* 单导联无耳夹脑电头戴
*/
class SingleBrainPulseBle
{
public:
    int setEegOcularRemoval(int enabled){if(enabled!=0&&enabled!=1)return 0;ocularEnabled_=enabled!=0;return 1;}
    int getEegOcularRemoval()const{return ocularEnabled_?1:0;}
    int getProcessedEeg(double* output,int capacity);
    int getEegOcularIntervals(int* starts,int* ends,int capacity);

    int setBrainStateAlgorithm(int mode){return single_EEG->setBrainStateAlgorithm(mode);}
    int getBrainStateAlgorithm()const{return single_EEG->brainStateAlgorithm();}

  // 容量安全的 PPG 分析接口；参数及返回值与对应 C 导出接口一致。
  int setProcessedPpgFilter(int bandpassEnabled, double lowHz, double highHz, int order, double stopbandDb,
                            int smoothingEnabled, int windowMs);
  int setPpgUserInfo(int age, int sex);
  int getPpgHrvResult(PPG_HRV_RESULT *out, int *rr, int rrCapacity, double *frequency,
                      double *power, int spectrumCapacity, int *histogramX, int *histogramY,
                      int histogramCapacity);
  int getPpgAnalysisSampleRate();
  float getPpgAnalysisQuality();
  int getPpgRR(int *rr, int capacity);
  int getProcessedPpg(double *ppg, int capacity);
  int getProcessedPpgFiducials(int *on, int *sp, int *dn, int *dp, int *off, int capacity);
  int getBestPpgApgIndices(double* res);



  int getBestPpgSingleBeat(double *ppg, double *vpg, double *apg, int capacity, int *fiducials,
                           float *quality);
  int getBestPpgStatistics(double *mean, double *median, double *stddev, double *p25, double *p75,
                           double *iqr, double *skew, double *kurtosis, double *mad, int capacity,
                           float *quality);
  int getBestPpgStatisticName(int index, char *name, int capacity);

  // 共享 PPG/VPG/APG 分析器；波形来自原始 PPG，与显示滤波设置无关。
  PPGPulsePro *pulseAnalysis()
  {
      return appgPro ? &appgPro->pulseAnalysis() : nullptr; }
	SingleBrainPulseBle();
	~SingleBrainPulseBle();
	void SingleEPGDevice_TransByteData(unsigned char* data, int dataLen, double* PPGWave, double* APPGWave, double* ECGWave, double* index);
	void getEEGIndex(double* energyIndex, double* brainIndex);
    int setAttentionAlgorithm(int mode){return single_EEG->setAttentionAlgorithm(mode);}
    int getAttentionAlgorithm()const{return single_EEG->attentionAlgorithm();}
    int setRelaxationAlgorithm(int mode){return single_EEG->setRelaxationAlgorithm(mode);}
    int getRelaxationAlgorithm()const{return single_EEG->relaxationAlgorithm();}
	//存储文件解析
	void SingleEPGDevice_TransByteData(unsigned char* data, int dataLen, double* IR_PPGWave, double* Red_PPGWave, double* ECGWave);

	void setWaveShowType(int b);
	bool setOutputPpgLowPass(bool enabled, double cutoffHz);
	bool setOutputPpgHighPass(bool enabled, double cutoffHz);
	bool setOutputEegBandPass(bool enabled, double lowHz, double highHz);
	void SetUserInfo(int age, int sex);
	void SingleEPGDevice_TransByteData2(unsigned char* data, int dataLen, double* PPGWave, double* APPGWave, double* EEGWave, double* temp, double* index);
	void setStart();

	void getBP(unsigned char* BP);
	int getRR(int* RRInterval);

	double calcRelaxScore(int* rrArray, int len);
	void getHistogramData(int* HistogramXData, int* HistogramYData, int IntervalNum);
	int getDualChannelEEGDevice_Spectrum(double* f, double* psd);
	void getHRVIndex(double* hrv_TimeIndex, double* hrv_frequencyIndex, double* hrv_mentalPressureIndex, double* hrv_autonomicNerveIndex, double* hrv_nonLinearIndex);
	void getAPPGIndex(double* presentPPG, double* presentAPPG, int* presentPPG_len, int* presentAPPG_Feats, double* res);
	void getAPPGIndex_New(double* p, double* a, double* v, int* f, double* amps, double* res) { appgPro->getAPPGIndex_New(p, a, v, f, amps, res); }
	void getPPGRealTimeIndex(double* realTimeIndex);
	float getPPGSignalQuality();
	double freq[513], psd[513];
private:
    bool ocularEnabled_=true;
    std::vector<double> ocularHistory_,ocularProcessed_;
    std::size_t ocularCachedCount_=0;
    std::vector<std::pair<int,int>> ocularIntervals_;
    void refreshOcularCache();
    void appendAnalysisEeg(double value);

    int attentionValidSamples_=0; // 连续佩戴有效样点数，预览期间同样累积，最多2048。
	double filterOutputPpg(double raw, bool red);
	double filterOutputEeg(double raw);
	Iir::Butterworth::LowPass<3> output_ir_lp, output_red_lp;
	Iir::Butterworth::HighPass<2> output_ir_hp, output_red_hp;
	Iir::Butterworth::BandPass<2> output_eeg_bp;
	bool outputPpgLowPassEnabled, outputPpgHighPassEnabled, outputEegBandPassEnabled;
	void appendPpgQualitySample(double sample);
	std::vector<double> ppg_quality_buffer;
	double TransPPG(unsigned char* ppgdata);
	double TransEEGData(unsigned char* EEG_Byte_Data);
	bool IsBrainWaveEleOff, isPPGWaveEleOff;
	int EleNum = 0;
	std::vector<double>TempIR;
	const int EEGAnaTime = 2048;//8秒钟
	double* LeftEEG;
	double* RightEEG;
	
	int SampleNum;
	bool WaveShowType;//真-滤波信号，假-原始信号
	int SampleRate;
	bool flag;
	double eeg_LowCutOff, eeg_HighCutOff;//脑电带通滤波参数
	double ppg_Comp_HighCutOff, ppg_Comp_LowCutOff;//计算心率血氧等低通滤波参数,高通滤波参数

	double appg_LowCutOff1, appg_LowCutOff2;
	bool startFlag;
	Iir::Butterworth::LowPass<2>bwf_ForIR_LP, bwf_ForRed_LP;
	Iir::Butterworth::LowPass<2>bwf_ForTemp_LP;
	Iir::Butterworth::BandPass<2>bwf_ForEEG_BandPass;
	Iir::Butterworth::HighPass<2>butterworthFilter_HP_ForIR, butterworthFilter_HP_ForRed;
	Iir::Butterworth::LowPass<3>bwf_ForIR_LP_forShow, bwf_ForRed_LP_forShow;


	RealTimePPGFeatsExtract* realTimePPGFeatsExtract;
	RealTimeAPPGGenerate* realTimeAppgGenerate;
	AppgPro* appgPro;
	SingleEEGPro* single_EEG;//
	int age; int sex;
	xyshare::PulseHrvCache* computeHRV;
	std::vector<int>rr;

	


};
