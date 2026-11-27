#pragma once
#include "xyshare/algorithms/eeg/DocumentBandStateEstimator.h"
#include "xyshare/algorithms/eeg/EegRelaxationEstimator.h"
#include "xyshare/algorithms/eeg/SingleEegAttentionEstimator.h"
#include "xyshare/algorithms/eeg/Base_EEG_Index.h"
#include "xyshare/core/numeric/ProgressivePro.h"
#include "xyshare/core/numeric/OverlimitPro.h"


class SingleEEGPro
{
public:
	SingleEEGPro(int SampleRate);
	~SingleEEGPro();
	void setProgressivePro_flag(bool b);
	int cal_fft_len(int len);
	void setRelax_PPG(double relax);
	Base_EEG_Index ComputeBase_EEGIndex(double* eegdata, int nfft);
	Base_EEG_Index ComputeBase_EEGIndex2(double* eegdata, int nfft);
    // 仅单导设备启用新版脑电主导放松评分，默认保留其它设备的旧行为。
    void setEegRelaxationEnabled(bool enabled,bool allowSlowDominance=false){eegRelaxationEnabled_=enabled;relaxAllowSlowDominance_=allowSlowDominance;relaxationEstimator_.reset();}
    // 0原算法（默认），1单导实验评分；重复设置不清空平滑状态。
    int setAttentionAlgorithm(int mode) {
        if (mode < 0 || mode > 2) return 0;
        if (mode != attentionAlgorithm()) attentionEstimator_.reset();
        attentionOverride_ = mode;
        if (mode < 2) attentionAlgorithm_ = mode;
        return 1;
    }
    int attentionAlgorithm() const {
        return attentionOverride_ >= 0 ? attentionOverride_ : (brainStateAlgorithm_ ? 2 : attentionAlgorithm_);
    }
    int setRelaxationAlgorithm(int mode) {
        if (mode < 0 || mode > 2) return 0;
        relaxationOverride_ = mode;
        return 1;
    }
    int relaxationAlgorithm() const {
        return relaxationOverride_ >= 0 ? relaxationOverride_ : brainStateAlgorithm_;
    }
    // 0保留当前原有算法组合，1文档频段占比法；独立于原专注度0/1选择。
    int setBrainStateAlgorithm(int mode) {
        if (mode < 0 || mode > 2) return 0;
        const int previousAttention = attentionAlgorithm();
        brainStateAlgorithm_ = mode;
        attentionOverride_ = relaxationOverride_ = -1;
        if (attentionAlgorithm() != previousAttention) attentionEstimator_.reset();
        return 1;
    }
    int brainStateAlgorithm()const{return brainStateAlgorithm_;}
    void resetAttentionEstimator(){attentionEstimator_.reset();}
private:
    int attentionAlgorithm_=0;
    int attentionOverride_=-1;
    int relaxationOverride_=-1;
    int brainStateAlgorithm_=0;
    xyshare::SingleEegAttentionEstimator attentionEstimator_;
    bool eegRelaxationEnabled_=false;
    bool relaxAllowSlowDominance_=false;
    xyshare::EegRelaxationEstimator relaxationEstimator_;
	int SampleRate;//信号采样率
	bool ProgressivePro_flag;//指标渐进处理标记，防止前后指标波动过大处理的标记
	ProgressivePro* pp_Attension;
	ProgressivePro* pp_Relax;
	ProgressivePro* pp_Fatigure;
	OverlimitPro* op;
	int relax_useppg;
};

