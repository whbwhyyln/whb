#include <algorithm>
#include "xyshare/algorithms/eeg/SingleOcularStrong.h"
#include <limits>
#include "xyshare/algorithms/ppg/PulseHrvOutputs.h"
#include "xyshare/algorithms/ppg/PulseCompatibility.h"
#include "xyshare/devices/eeg/single/SingleBrainPulseBle.h"
#include "xyshare/core/numeric/ShareAlg.h"
#include <cmath>

/*
* 单导联无耳夹脑电头戴处理算法
*/
SingleBrainPulseBle::SingleBrainPulseBle()
{
	SampleRate = 250;//默认采样率
	outputPpgLowPassEnabled = true;
	outputPpgHighPassEnabled = true;
	outputEegBandPassEnabled = true;
	output_ir_lp.setup(SampleRate, 5.0);
	output_red_lp.setup(SampleRate, 5.0);
	output_ir_hp.setup(SampleRate, 0.1);
	output_red_hp.setup(SampleRate, 0.1);
	output_eeg_bp.setup(SampleRate, 21.5, 37.0);
	IsBrainWaveEleOff = true;//默认没带脑电传感器
	isPPGWaveEleOff = true;//默认没佩戴脉搏波传感器
	EleNum = 0;//用于判断脱落，如果连续250个点满足条件则不脱落
	TempIR.clear();
	startFlag = false;
	flag = true;
	LeftEEG = new double[8 * 256];
	RightEEG = new double[8 * 256];
	for (int i = 0; i < 8 * SampleRate; i++) {
		LeftEEG[i] = 0;
		RightEEG[i] = 0;
	}
	SampleNum = 0;

	eeg_LowCutOff = 3.0; eeg_HighCutOff = 40;//默认脑电带通滤波参数
	ppg_Comp_HighCutOff = 0.1;
	ppg_Comp_LowCutOff = 1; //默认计算心率血氧等低通滤波参数

	WaveShowType = true;//默认滤波显示
	appg_LowCutOff1 = 3.0; appg_LowCutOff2 = 3.0;
    //用于计算
	bwf_ForIR_LP.setup(SampleRate, ppg_Comp_LowCutOff);
	bwf_ForRed_LP.setup(SampleRate, ppg_Comp_LowCutOff);
	//用于显示
	bwf_ForIR_LP_forShow.setup(SampleRate, 5);
	bwf_ForRed_LP_forShow.setup(SampleRate, 5);
	bwf_ForTemp_LP.setup(SampleRate, 1);

    bwf_ForEEG_BandPass.setup(SampleRate, (eeg_LowCutOff + eeg_HighCutOff) / 2, eeg_HighCutOff - eeg_LowCutOff);

	butterworthFilter_HP_ForIR.setup(SampleRate, ppg_Comp_HighCutOff);//对红外脉搏波高通处理
	butterworthFilter_HP_ForRed.setup(SampleRate, ppg_Comp_HighCutOff);//对红光脉搏波高通处理
    appgPro = new AppgPro(SampleRate);
    realTimeAppgGenerate = new RealTimeAPPGGenerate(SampleRate);
    realTimeAppgGenerate->initial_ppg_diff_lp(appg_LowCutOff1);
    realTimeAppgGenerate->initial_appg_diff_lp(appg_LowCutOff2);

	for (int i = 0; i < 513; i++)
	{
		freq[i] = 0;
		psd[i] = 0;
	}
    realTimePPGFeatsExtract = new RealTimePPGFeatsExtract(SampleRate, DeviceType::EEGBrain);
    single_EEG = new SingleEEGPro(SampleRate);
    single_EEG->setEegRelaxationEnabled(false); // Default to the legacy alpha/(beta+theta) score.
    age = 20;
    sex = 0;
    computeHRV = new xyshare::PulseHrvCache(SampleRate, 0.20);

}
SingleBrainPulseBle::~SingleBrainPulseBle()
{
	delete[] LeftEEG;
	delete[] RightEEG;
    delete appgPro;
    delete realTimeAppgGenerate;
    delete realTimePPGFeatsExtract;
    delete single_EEG;
    delete computeHRV;

}
void SingleBrainPulseBle::SingleEPGDevice_TransByteData(unsigned char* data, int dataLen, double* PPGWave, double* APPGWave, double* EEGWave, double* index)
{
	if (dataLen == 186 && data[0] == 0xFF && data[1] == 0xF2)
	{
		double Battery = data[2];//电量
		double eleOff = data[3];//脱落
		int temp1 = (data[4] & 0xff) << 8;
		int temp2 = data[5] & 0xff;
		double temp = ((double)temp1 + temp2) / 256.0;
		unsigned char IR_Byte_Data[3], Red_Byte_Data[3], EEG_Byte_Data[3];
		index[0] = Battery;//电量
		index[1] = eleOff;//脱落
		index[2] = temp;//体温
		for (int i = 0; i < 20; i++)
		{
			IR_Byte_Data[0] = (data[6 + 6 * i + 0] & 0xff);
			IR_Byte_Data[1] = (data[6 + 6 * i + 1] & 0xff);
			IR_Byte_Data[2] = (data[6 + 6 * i + 2] & 0xff);

			Red_Byte_Data[0] = (data[6 + 6 * i + 3] & 0xff);
			Red_Byte_Data[1] = (data[6 + 6 * i + 4] & 0xff);
			Red_Byte_Data[2] = (data[6 + 6 * i + 5] & 0xff);

			EEG_Byte_Data[0] = (data[126 + 3 * i + 0] & 0xff);
			EEG_Byte_Data[1] = (data[126 + 3 * i + 1] & 0xff);
			EEG_Byte_Data[2] = (data[126 + 3 * i + 2] & 0xff);

			double raw_EEG = TransEEGData(EEG_Byte_Data);

			double raw_ir = TransPPG(IR_Byte_Data);
			double raw_red = TransPPG(Red_Byte_Data);
			float appg = realTimeAppgGenerate->getAPPG(-1 * raw_ir);
			double filterEEG = bwf_ForEEG_BandPass.filter(raw_EEG);

			double ir_ = bwf_ForIR_LP.filter(raw_ir);
			double red_ = bwf_ForRed_LP.filter(raw_red);
			double ir_forshow = bwf_ForIR_LP_forShow.filter(raw_ir);
			double red_forshow = bwf_ForRed_LP_forShow.filter(raw_red);
			double filterir = butterworthFilter_HP_ForIR.filter(ir_forshow);
			double filterred = butterworthFilter_HP_ForRed.filter(red_forshow);
			double output_ir = filterOutputPpg(raw_ir, false);
			filterOutputPpg(raw_red, true);
			double output_eeg = filterOutputEeg(raw_EEG);

			if (WaveShowType)
			{
				EEGWave[i] = output_eeg;
				PPGWave[i] = output_ir;
				APPGWave[i] = appg;
			}
			else
			{
				EEGWave[i] = raw_EEG;
				PPGWave[i] = raw_ir;
				APPGWave[i] = raw_red;
			}
			IsBrainWaveEleOff = eleOff!=0;
            attentionValidSamples_=IsBrainWaveEleOff?0:std::min(2048,attentionValidSamples_+1);
			realTimePPGFeatsExtract->setDropped(IsBrainWaveEleOff);

			updateWindow_Left(LeftEEG, 2048, filterEEG);
            if(startFlag)appendAnalysisEeg(IsBrainWaveEleOff?std::numeric_limits<double>::quiet_NaN():filterEEG);
			updateWindow_Left(RightEEG, 2048, filterEEG);
			if (startFlag) {
				SampleNum += 1;
                realTimePPGFeatsExtract->ExtractFeats(ir_, red_);

				appendPpgQualitySample(-raw_red);
			}
		}
	}

}

void SingleBrainPulseBle::SingleEPGDevice_TransByteData2(unsigned char* data, int dataLen, double* PPGWave, double* APPGWave, double* EEGWave, double*tempWave,double* index)
{
	if (dataLen == 186 && data[0] == 0xFF && data[1] == 0xF2)
	{
		double Battery = data[2];//电量
		double eleOff = data[3];//脱落
		int temp1 = (data[4] & 0xff) << 8;
		int temp2 = data[5] & 0xff;
		double temp = ((double)temp1 + temp2) / 256.0;
		unsigned char IR_Byte_Data[3], Red_Byte_Data[3], EEG_Byte_Data[3];
		index[0] = Battery;//电量
		index[1] = eleOff;//脱落
		index[2] = temp;//体温
		for (int i = 0; i < 20; i++)
		{
			IR_Byte_Data[0] = (data[6 + 6 * i + 0] & 0xff);
			IR_Byte_Data[1] = (data[6 + 6 * i + 1] & 0xff);
			IR_Byte_Data[2] = (data[6 + 6 * i + 2] & 0xff);

			Red_Byte_Data[0] = (data[6 + 6 * i + 3] & 0xff);
			Red_Byte_Data[1] = (data[6 + 6 * i + 4] & 0xff);
			Red_Byte_Data[2] = (data[6 + 6 * i + 5] & 0xff);

			EEG_Byte_Data[0] = (data[126 + 3 * i + 0] & 0xff);
			EEG_Byte_Data[1] = (data[126 + 3 * i + 1] & 0xff);
			EEG_Byte_Data[2] = (data[126 + 3 * i + 2] & 0xff);

			double raw_EEG = TransEEGData(EEG_Byte_Data);

			double raw_ir = TransPPG(IR_Byte_Data);
			double raw_red = TransPPG(Red_Byte_Data);
			float appg = realTimeAppgGenerate->getAPPG(-1 * raw_ir);
			double filterEEG = bwf_ForEEG_BandPass.filter(raw_EEG);

			double ir_ = bwf_ForIR_LP.filter(raw_ir);
			double red_ = bwf_ForRed_LP.filter(raw_red);
			double ir_forshow = bwf_ForIR_LP_forShow.filter(raw_ir);
			double red_forshow = bwf_ForRed_LP_forShow.filter(raw_red);
			double filterir = butterworthFilter_HP_ForIR.filter(ir_forshow);
			double filterred = butterworthFilter_HP_ForRed.filter(red_forshow);
			double output_ir = filterOutputPpg(raw_ir, false);
			double output_red = filterOutputPpg(raw_red, true);
			double output_eeg = filterOutputEeg(raw_EEG);
			if (flag)
			{
				flag = false;
				for (int kk = 0; kk < 4*SampleRate; kk++)
				{
					ir_forshow = bwf_ForIR_LP_forShow.filter(raw_ir);
					red_forshow = bwf_ForRed_LP_forShow.filter(raw_red);
					filterir = butterworthFilter_HP_ForIR.filter(ir_forshow);
					filterred = butterworthFilter_HP_ForRed.filter(red_forshow);
					output_eeg = filterOutputEeg(raw_EEG);
				}
			}
			double filtertemp = bwf_ForTemp_LP.filter(temp);
			EEGWave[i] = output_eeg;
			PPGWave[i] = output_red;
			APPGWave[i] = output_ir;
			tempWave[i] = filtertemp;
			IsBrainWaveEleOff = eleOff != 0;
            attentionValidSamples_=IsBrainWaveEleOff?0:std::min(2048,attentionValidSamples_+1);
			realTimePPGFeatsExtract->setDropped(IsBrainWaveEleOff);

			updateWindow_Left(LeftEEG, 2048, filterEEG);
            if(startFlag)appendAnalysisEeg(IsBrainWaveEleOff?std::numeric_limits<double>::quiet_NaN():filterEEG);
			updateWindow_Left(RightEEG, 2048, filterEEG);
			if (startFlag) {
				SampleNum += 1;
				realTimePPGFeatsExtract->ExtractFeats(ir_, red_);

				appendPpgQualitySample(-raw_ir);
			}
		}
	}

}
void SingleBrainPulseBle::appendAnalysisEeg(double value){ocularHistory_.push_back(value);}
void SingleBrainPulseBle::refreshOcularCache(){
        if(ocularCachedCount_!=ocularHistory_.size()){
            // 无效佩戴区间保留NaN，各连续有效区间独立处理，避免滤波跨过缺失段。
            auto result=ocularHistory_;std::vector<std::pair<int,int>> intervals;std::size_t first=0;
            while(first<result.size()){while(first<result.size()&&!std::isfinite(result[first]))++first;auto end=first;while(end<result.size()&&std::isfinite(result[end]))++end;if(end>first){std::vector<double> segment(ocularHistory_.begin()+first,ocularHistory_.begin()+end);std::vector<std::pair<int,int>> events;auto processed=xyshare::single_ocular::process(segment,&events);for(auto e:events)intervals.emplace_back(int(first)+e.first,int(first)+e.second);std::copy(processed.begin(),processed.end(),result.begin()+first);}first=end;}
            ocularProcessed_.swap(result);ocularIntervals_.swap(intervals);ocularCachedCount_=ocularHistory_.size();
        }
}
int SingleBrainPulseBle::getEegOcularIntervals(int* starts,int* ends,int capacity){
    if(capacity<0||((!starts||!ends)&&!(!starts&&!ends&&capacity==0)))return -1;
    if(ocularHistory_.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))return -4;
    try{refreshOcularCache();const int count=static_cast<int>(ocularIntervals_.size());if(!starts)return count;if(capacity<count)return -2;
        for(int i=0;i<count;++i){starts[i]=ocularIntervals_[i].first;ends[i]=ocularIntervals_[i].second;}return count;
    }catch(...){return -4;}
}
int SingleBrainPulseBle::getProcessedEeg(double* output,int capacity){
    if(capacity<0||(!output&&capacity!=0))return -1;
    if(ocularHistory_.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))return -4;
    const int count=static_cast<int>(ocularHistory_.size());if(!output)return count;if(capacity<count)return -2;
    try{
        refreshOcularCache();
        std::copy(ocularProcessed_.begin(),ocularProcessed_.end(),output);return count;
    }catch(...){return -4;}
}
void SingleBrainPulseBle::setStart()
{
    ocularHistory_.clear();ocularProcessed_.clear();ocularIntervals_.clear();ocularCachedCount_=0;
    startFlag = true;
    appgPro->resetPulseAnalysis();
}

void SingleBrainPulseBle::appendPpgQualitySample(double sample)
{
	ppg_quality_buffer.push_back(sample);
    appgPro->inputRawPpg(sample);
	const std::size_t maxSamples = static_cast<std::size_t>(SampleRate * 10);
	if (ppg_quality_buffer.size() > maxSamples) {
		ppg_quality_buffer.erase(ppg_quality_buffer.begin());
	}
}

float SingleBrainPulseBle::getPPGSignalQuality()
{
	return appgPro->pulseAnalysis().quality();
}
double SingleBrainPulseBle::TransEEGData(unsigned char* EEG_Byte_Data)
{
	int v0 = (EEG_Byte_Data[0] & 0x7f) << 16;
	int v1 = (EEG_Byte_Data[1] & 0xff) << 8;
	int v2 = (EEG_Byte_Data[2] & 0xff);
	double teegdata;
	if (EEG_Byte_Data[0] >= 128) {
		teegdata = ((double)v0 + (double)v1 + (double)v2 - 8388608.0) * 1.2 / 8388608.0;
	}
	else {
		teegdata = ((double)v0 + (double)v1 + (double)v2) * 1.2 / 8388608.0;
	}
	return teegdata*1000000/12;
}
double SingleBrainPulseBle::TransPPG(unsigned char* ppgdata)
{
	int v0 = (ppgdata[0] & 0x1f) << 16;
	int v1 = (ppgdata[1] & 0xff) << 8;
	int v2 = (ppgdata[2] & 0xff);
	double tppgdata;
	if (ppgdata[0] >= 32) {
		tppgdata = ((double)v0 + (double)v1 + (double)v2 - 2097152.0) * 1.2 * 1000 / 2097152.0;
	}
	else {
		tppgdata = ((double)v0 + (double)v1 + (double)v2) * 1.2 * 1000 / 2097152.0;
	}
	return tppgdata;
}

void SingleBrainPulseBle::getEEGIndex(double* energyIndex, double* brainIndex)
{
    const bool legacy = single_EEG->attentionAlgorithm()==0 && single_EEG->relaxationAlgorithm()==0;
    if ((ocularEnabled_ && IsBrainWaveEleOff) || (legacy && !IsBrainWaveEleOff && attentionValidSamples_<2048)){std::fill_n(energyIndex,8,std::numeric_limits<double>::quiet_NaN());std::fill_n(brainIndex,4,std::numeric_limits<double>::quiet_NaN());return;}
	if (IsBrainWaveEleOff)
	{
		for (int i = 0; i < 8; i++)
			energyIndex[i] = 0;
		for (int i = 0; i < 4; i++)
			brainIndex[i] = 0;
        if(single_EEG->attentionAlgorithm()==1){single_EEG->resetAttentionEstimator();brainIndex[0]=brainIndex[3]=std::numeric_limits<double>::quiet_NaN();}
	}
	else {
        // 新单导放松评分只使用脑电，无需每次查询分配全程RR缓冲区。
        std::vector<double> cleaned;
        double* analysis=LeftEEG;
        // Legacy attention and relaxation use the band-pass EEG directly.
        if(ocularEnabled_ && !legacy){
            // 15秒处理，尾部留3秒，取其之前2048点，避免边界未收敛的伪迹进入指标。
            if(ocularHistory_.size()<3750){std::fill_n(energyIndex,8,std::numeric_limits<double>::quiet_NaN());std::fill_n(brainIndex,4,std::numeric_limits<double>::quiet_NaN());return;}
            try{std::vector<double> window(ocularHistory_.end()-3750,ocularHistory_.end());cleaned=xyshare::single_ocular::process(window);analysis=cleaned.data()+3750-750-2048;}
            catch(...){std::fill_n(energyIndex,8,std::numeric_limits<double>::quiet_NaN());std::fill_n(brainIndex,4,std::numeric_limits<double>::quiet_NaN());return;}
        }
        Base_EEG_Index base_eegIndex = single_EEG->ComputeBase_EEGIndex(analysis, 2048);
        energyIndex[0] = base_eegIndex.DeltaE;
        energyIndex[1] = base_eegIndex.ThetaE;
        energyIndex[2] = base_eegIndex.LowAlphaE;
        energyIndex[3] = base_eegIndex.HighAlphaE;
        energyIndex[4] = base_eegIndex.LowBetaE;
        energyIndex[5] = base_eegIndex.HighBetaE;
        energyIndex[6] = base_eegIndex.LowGammaE;
        energyIndex[7] = base_eegIndex.HighGammaE;
        brainIndex[0] = base_eegIndex.Attension;
		//百分化处理
		double sum = 0;
		for (int i = 0; i < 8; i++)
		{
			sum += energyIndex[i];
		}
		for (int i = 0; i < 8; i++)
		{
			energyIndex[i] = energyIndex[i] * 100 / sum;
		}
		brainIndex[0] = base_eegIndex.Attension;
		brainIndex[1] = base_eegIndex.Relax;
		brainIndex[2] = 0;
		brainIndex[3] = base_eegIndex.Fatigure;
        if(single_EEG->attentionAlgorithm()==1&&attentionValidSamples_<2048){single_EEG->resetAttentionEstimator();brainIndex[0]=brainIndex[3]=std::numeric_limits<double>::quiet_NaN();}
	}
    if (IsBrainWaveEleOff || attentionValidSamples_ < 2048) {
        const double invalid = std::numeric_limits<double>::quiet_NaN();
        if (single_EEG->attentionAlgorithm() == 2) brainIndex[0] = brainIndex[3] = invalid;
        if (single_EEG->relaxationAlgorithm() != 0) brainIndex[1] = brainIndex[3] = invalid;
    }

}

void SingleBrainPulseBle::SingleEPGDevice_TransByteData(unsigned char* data, int dataLen, double* IR_PPGWave, double* Red_PPGWave, double* ECGWave)
{
    unsigned char IR_Byte_Data[3], Red_Byte_Data[3], EEG_Byte_Data[3];
    for (int i = 0; i < 10; i++)
    {
        IR_Byte_Data[0] = (data[6 * i + 0] & 0xff);
        IR_Byte_Data[1] = (data[6 * i + 1] & 0xff);
        IR_Byte_Data[2] = (data[6 * i + 2] & 0xff);

        Red_Byte_Data[0] = (data[6 * i + 3] & 0xff);
        Red_Byte_Data[1] = (data[6 * i + 4] & 0xff);
        Red_Byte_Data[2] = (data[6 * i + 5] & 0xff);

        EEG_Byte_Data[0] = (data[60 + 3 * i + 0] & 0xff);
        EEG_Byte_Data[1] = (data[60 + 3 * i + 1] & 0xff);
        EEG_Byte_Data[2] = (data[60 + 3 * i + 2] & 0xff);

        double raw_EEG = TransEEGData(EEG_Byte_Data);

        double raw_ir = TransPPG(IR_Byte_Data);
        double raw_red = TransPPG(Red_Byte_Data);
        ECGWave[i] = raw_EEG;
        IR_PPGWave[i] = raw_ir;
        Red_PPGWave[i] = raw_red;     
		if (startFlag) {
			appendPpgQualitySample(-raw_red);
		}
    }

}

/*
* 设置各路波形是否滤波显示
*/
void SingleBrainPulseBle::setWaveShowType(int b)
{
	if (b == 1)
		this->WaveShowType = true;
	else
		this->WaveShowType = false;

}
bool SingleBrainPulseBle::setOutputPpgLowPass(bool enabled, double cutoffHz)
{
	if (!std::isfinite(cutoffHz) || cutoffHz <= 0.0 || cutoffHz >= SampleRate / 2.0) return false;
	output_ir_lp.setup(SampleRate, cutoffHz);
	output_red_lp.setup(SampleRate, cutoffHz);
	outputPpgLowPassEnabled = enabled;
	return true;
}

bool SingleBrainPulseBle::setOutputPpgHighPass(bool enabled, double cutoffHz)
{
	if (!std::isfinite(cutoffHz) || cutoffHz <= 0.0 || cutoffHz >= SampleRate / 2.0) return false;
	output_ir_hp.setup(SampleRate, cutoffHz);
	output_red_hp.setup(SampleRate, cutoffHz);
	outputPpgHighPassEnabled = enabled;
	return true;
}

bool SingleBrainPulseBle::setOutputEegBandPass(bool enabled, double lowHz, double highHz)
{
	if (!std::isfinite(lowHz) || !std::isfinite(highHz) || lowHz <= 0.0 ||
		highHz <= lowHz || highHz >= SampleRate / 2.0) return false;
	output_eeg_bp.setup(SampleRate, (lowHz + highHz) / 2.0, highHz - lowHz);
	outputEegBandPassEnabled = enabled;
	return true;
}

double SingleBrainPulseBle::filterOutputPpg(double raw, bool red)
{
	double output = -raw;
	if (red) {
		if (outputPpgLowPassEnabled) output = output_red_lp.filter(output);
		if (outputPpgHighPassEnabled) output = output_red_hp.filter(output);
	} else {
		if (outputPpgLowPassEnabled) output = output_ir_lp.filter(output);
		if (outputPpgHighPassEnabled) output = output_ir_hp.filter(output);
	}
	return output;
}

double SingleBrainPulseBle::filterOutputEeg(double raw)
{
	return outputEegBandPassEnabled ? output_eeg_bp.filter(raw) : raw;
}

void SingleBrainPulseBle::SetUserInfo(int age, int sex)
{
    this->age = age;
    this->sex = sex;
    
    appgPro->setUserInfo(age, sex);
    computeHRV->SetUserInfo(age, sex);
}
void SingleBrainPulseBle::getPPGRealTimeIndex(double* realTimeIndex)
{
    float rt[5];
    realTimePPGFeatsExtract->getRealTimeIndex(rt);
	if (IsBrainWaveEleOff) {
		realTimeIndex[0] = 0;
		realTimeIndex[1] = 0;
		realTimeIndex[2] = 0;
	}
	else {
		realTimeIndex[0] = rt[0];
		realTimeIndex[1] = rt[1];
		realTimeIndex[2] = rt[2];
	}

}

void SingleBrainPulseBle::getBP(unsigned char* BP)
{
    float rt[5];
    realTimePPGFeatsExtract->getRealTimeIndex(rt);
    if (IsBrainWaveEleOff) {
        BP[0] = 0;
        BP[1] = 0;
    }
    else {
        BP[0] = rt[3];
        BP[1] = rt[4];
    }
    
}

int SingleBrainPulseBle::getRR(int* RRInterval)
{
    return xyshare::copyPulseRr(pulseAnalysis(),RRInterval);
}


double SingleBrainPulseBle::calcRelaxScore(int* rrArray, int len)
{
	if (rrArray == nullptr || len <= 0)
	{
		return -1.0;
	}

	// 取最新最多30个RR间期
	int useLen;
	int* pStart;
	if (len > 30)
	{
		useLen = 30;
		pStart = rrArray + (len - 30);   // 指向数组末尾30个的起始位置
	}
	else
	{
		useLen = len;
		pStart = rrArray;
	}

	// 第一步：双重过滤：生理范围 + 相邻突变过滤
	double* validRR = new double[useLen];
	int validCount = 0;
	for (int i = 0; i < useLen; ++i)
	{
		int rr = pStart[i];
		// 基础生理范围
		if (rr < 300 || rr > 2000)
		{
			continue;
		}
		double currRr = static_cast<double>(rr);
		if (validCount == 0)
		{
			validRR[validCount++] = currRr;
		}
		else
		{
			double prev = validRR[validCount - 1];
			double ratio = currRr / prev;
			// 相对变化超过±30%判定伪差丢弃
			if (ratio >= 0.70 && ratio <= 1.30)
			{
				validRR[validCount++] = currRr;
			}
		}
	}

	// RMSSD计算最低有效样本：至少5个有效RR，小于则数据不可信返回‑1
	if (validCount < 5)
	{
		delete[] validRR;
		return -1.0;
	}

	// 计算RMSSD
	double sumDiffSquare = 0.0;
	for (int i = 0; i < validCount - 1; ++i)
	{
		double diff = validRR[i + 1] - validRR[i];
		sumDiffSquare += diff * diff;
	}
	double rmssd = std::sqrt(sumDiffSquare / (validCount - 1));

	// sigmoid映射0‑100放松度
	const double midRmssd = 35.0;
	const double k = 0.065;
	double rawScore = 100.0 / (1.0 + std::exp(-k * (rmssd - midRmssd)));

	// 手动限幅
	double score = rawScore;
	if (score < 0.0) score = 0.0;
	if (score > 100.0) score = 100.0;

	delete[] validRR;
	return score;
}

void SingleBrainPulseBle::getHistogramData(int* HistogramXData, int* HistogramYData, int IntervalNum)
{
	computeHRV->Cal_HistogramData(HistogramXData, HistogramYData, IntervalNum);

}
int SingleBrainPulseBle::getDualChannelEEGDevice_Spectrum(double* f, double* psd)
{
	HRVIndex hrvindex = computeHRV->getResult();
	int fft_len = hrvindex.freq.fft_len;
	for (int i = 0; i < fft_len; i++)
	{
		f[i] = hrvindex.freq.freq[i];
		psd[i] = hrvindex.freq.psd[i];
	}
	return fft_len;
}
void SingleBrainPulseBle::getHRVIndex(double* hrv_TimeIndex, double* hrv_frequencyIndex, double* hrv_mentalPressureIndex, double* hrv_autonomicNerveIndex, double* hrv_nonLinearIndex)
{
    // HRV和精神压力只使用PPGPulsePro产生的毫秒RR，绝不读取旧峰缓冲区。
    computeHRV->update(pulseAnalysis());
    const auto index=computeHRV->getResult();
    rr=index.rr;
    xyshare::writeLegacyHrv(index,hrv_TimeIndex,hrv_frequencyIndex,hrv_mentalPressureIndex,hrv_autonomicNerveIndex,hrv_nonLinearIndex);
}

void SingleBrainPulseBle::getAPPGIndex(double* presentPPG, double* presentAPPG, int* presentPPG_len, int* presentAPPG_Feats, double* res)
{
    xyshare::writeLegacyApg(pulseAnalysis(),presentPPG,presentAPPG,presentPPG_len,presentAPPG_Feats,res);
}

// PPG 查询在设备类中完成；导出层只转发参数与返回值。

int SingleBrainPulseBle::setProcessedPpgFilter(int bandpassEnabled, double lowHz, double highHz, int order,
                                               double stopbandDb, int smoothingEnabled, int windowMs)
{
    auto *p = pulseAnalysis();
    return p && p->setProcessedFilter(bandpassEnabled, lowHz, highHz, order, stopbandDb, smoothingEnabled,
                                      windowMs)
               ? 1
               : 0;
}

int SingleBrainPulseBle::setPpgUserInfo(int age, int sex)
{
    auto *p = pulseAnalysis();
    if (!p || age < 1 || age > 120 || (sex != 0 && sex != 1))
        return 0;
    p->setUserInfo(age, sex);
    return 1;
}

int SingleBrainPulseBle::getPpgHrvResult(PPG_HRV_RESULT *out, int *rr, int rrCapacity,
                                         double *frequency, double *power, int spectrumCapacity,
                                         int *histogramX, int *histogramY, int histogramCapacity)
{
    return ppg::writePulseHrv(pulseAnalysis(), out, rr, rrCapacity, frequency, power,
                              spectrumCapacity, histogramX, histogramY, histogramCapacity);
}

int SingleBrainPulseBle::getPpgAnalysisSampleRate()
{
    auto *p = pulseAnalysis();
    return p ? p->sampleRate() : 0;
}

float SingleBrainPulseBle::getPpgAnalysisQuality()
{
    auto *p = pulseAnalysis();
    return p ? p->quality() : -1.0f;
}

int SingleBrainPulseBle::getPpgRR(int *rr, int capacity)
{
    auto *p = pulseAnalysis();
    if (!p)
        return 0;
    const auto values = p->rrMilliseconds();

    const int n = static_cast<int>(values.size());
    if (n == 0)
        return 0;

    if (capacity < n || !rr)
        return -n;
    std::copy(values.begin(), values.end(), rr);
    return n;
}

int SingleBrainPulseBle::getProcessedPpg(double *ppg, int capacity)
{
    auto *p = pulseAnalysis();
    if (!p)
        return 0;
    const auto &values = p->processedWave();

    const int n = static_cast<int>(values.size());
    if (n == 0)
        return 0;

    if (capacity < n || !ppg)
        return -n;
    std::copy(values.begin(), values.end(), ppg);
    return n;
}

int SingleBrainPulseBle::getProcessedPpgFiducials(int *on, int *sp, int *dn, int *dp, int *off, int capacity)
{
    auto *p = pulseAnalysis();
    return p ? p->getProcessedFiducials(on, sp, dn, dp, off, capacity) : 0;
}

int SingleBrainPulseBle::getBestPpgApgIndices(double* res)
{
    return ppg::writeApgIndices(pulseAnalysis(),res);
}







int SingleBrainPulseBle::getBestPpgSingleBeat(double *ppg, double *vpg, double *apg, int capacity,
                                              int *fiducials, float *quality)
{
    auto *p = pulseAnalysis();
    return p ? p->getBestPpgSingleBeat(ppg, vpg, apg, capacity, fiducials, quality) : 0;
}

int SingleBrainPulseBle::getBestPpgStatistics(double *mean, double *median, double *stddev, double *p25,
                                              double *p75, double *iqr, double *skew, double *kurtosis,
                                              double *mad, int capacity, float *quality)
{
    auto *p = pulseAnalysis();
    return p ? p->getBestPpgStatistics(mean, median, stddev, p25, p75, iqr, skew, kurtosis, mad, capacity,
                                       quality)
             : 0;
}

int SingleBrainPulseBle::getBestPpgStatisticName(int index, char *name, int capacity)
{
    auto *p = pulseAnalysis();
    return p ? p->getBestPpgStatisticName(index, name, capacity) : 0;
}
