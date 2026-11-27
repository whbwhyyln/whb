#include "xyshare/algorithms/eeg/SingleEEGPro.h"
#include "xyshare/algorithms/spectral/FFTAlg.h"
#include <memory>
#include <vector>

/*
* 功能：单路脑电处理，计算脑波能量，专注度，放松度和脑疲劳度
*/
SingleEEGPro::SingleEEGPro(int SampleRate)
{
	this->SampleRate = SampleRate;
    ProgressivePro_flag = true;//默认使用渐进处理
    pp_Attension = new ProgressivePro(0.0, 10);
    pp_Relax = new ProgressivePro(0.0, 6);
    pp_Fatigure = new ProgressivePro(0.0, 6);
    op = new OverlimitPro(0, 100);
    relax_useppg = -1;
}

SingleEEGPro::~SingleEEGPro()
{
    delete pp_Attension;
    delete pp_Relax;
    delete pp_Fatigure;
    delete op;
}
void SingleEEGPro::setProgressivePro_flag(bool b)
{
    this->ProgressivePro_flag = b;
}
/*
* 计算fft需要的点数
*/
int SingleEEGPro::cal_fft_len(int len)
{
    int v1; // eax
    int i; // ecx
    int result; // eax

    v1 = len;
    for (i = 0; v1 != 1; v1 /= 2)
        ++i;
    result = 1;
    if (i > 0)
    {
        do
        {
            result *= 2;
            --i;
        } while (i);
    }
    return result;
}
void SingleEEGPro::setRelax_PPG(double relax)
{
    relax_useppg = relax;
}
Base_EEG_Index SingleEEGPro::ComputeBase_EEGIndex(double* eegdata,int nfft)
{
    int fft_len = cal_fft_len(nfft);
    // 预计算常量
    double PI = 3.1415926535897932384626433832795028841971;
    const double two_pi_over_256 = 2 * PI / fft_len;
    double window_sum = 0.0;
    // 准备FFT输入数据
    std::vector<double> v81(fft_len);
    for (int i = 0; i < fft_len; ++i) {
        double window = (1.0 - cos(i * two_pi_over_256)) * 0.5; // Hanning窗口
        v81[i] = eegdata[i] * window;
        window_sum += window * window;
    }

    double normalization_factor = window_sum / fft_len;


    std::vector<double> f1(nfft);
    std::vector<double> psd(nfft);
    FFT2(v81.data(), f1.data(), psd.data(), nfft, SampleRate);
    for (int i = 0; i < fft_len; i++) {
        psd[i] = psd[i] / normalization_factor;
    }
    
    //脑电各频段能量
    double DeltaE = 0, ThetaE = 0, LowAlphaE = 0, HighAlphaE = 0, LowBetaE = 0, HighBetaE = 0, LowGammaE = 0, HighGammaE = 0;
    for (int i = 0; i < nfft; i++) {
        if (f1[i] >= 2.5 && f1[i] < 4)
            DeltaE += psd[i];
        if (f1[i] >= 4 && f1[i] < 8)
            ThetaE += psd[i];
        if (f1[i] >= 8 && f1[i] < 10.5)
            LowAlphaE += psd[i];
        if (f1[i] >= 10.5 && f1[i] < 13)
            HighAlphaE += psd[i];
        if (f1[i] >= 13 && f1[i] < 21.5)
            LowBetaE += psd[i];
        if (f1[i] >= 21.5 && f1[i] < 30)
            HighBetaE += psd[i];
        if (f1[i] >= 30 && f1[i] < 40)
            LowGammaE += psd[i];
        if (f1[i] >= 40 && f1[i] < 50)
            HighGammaE += psd[i];
    }

    std::vector<double> psd_i(100, 0.0);
    for (int i = 0; i < nfft; i++)
    {
        if (f1[i] < 100) {
            if (f1[i] < 4)
            {
                psd_i[(int)f1[i]] += psd[i];
            }
            else if (f1[i] < 8) {
                psd_i[(int)f1[i]] += psd[i];
            }
            else if (f1[i] < 50) {
                psd_i[(int)f1[i]] += psd[i];
            }
            else if (f1[i] < 100)
            {
                psd_i[(int)f1[i]] += psd[i];
            }
        }
            
    }
    double AlphaE = LowAlphaE + HighAlphaE;
    double BetaE = LowBetaE + HighBetaE;
    double GammaE = LowGammaE + HighGammaE;

    

    //double Attension = BetaE * 20.0 / AlphaE; //专注度
    //double Attension = (AlphaE + BetaE)*150 / (AlphaE + BetaE + DeltaE + ThetaE + GammaE); //专注度
    double x = 1.5 * BetaE / ThetaE;//原先是1.5，修正系数，因为解析的时候从除以48变成除以4
    double Attension = 1 / (1 + exp(-2 * (x - 1))) * 95;
    if (ProgressivePro_flag)
        Attension=pp_Attension->getProValue(Attension);//波动大处理


    // 原专注度及其平滑照常运行，默认路径和切回后的原算法语义保持不变。
    if(attentionAlgorithm()==1)
        Attension=attentionEstimator_.evaluate(eegdata,nfft,ThetaE,AlphaE,BetaE,ProgressivePro_flag);

    x = 4*AlphaE / (BetaE + ThetaE);//放松度
    //double Relax = (ThetaE + DeltaE) * 50 / (AlphaE + BetaE + DeltaE + ThetaE + GammaE);//放松度
    double Relax= 1 / (1 + exp(-2 * (x - 1))) * 100;
    if(eegRelaxationEnabled_) {
        // 新单导评分仅使用当前脑电，不让无质量门的PPG分数覆盖脑电变化。
        Relax=relaxationEstimator_.evaluate(eegdata,nfft,SampleRate,ProgressivePro_flag,relaxAllowSlowDominance_);
    } else {
        if (relax_useppg != -1)Relax = 0.4 * Relax + 0.6 * relax_useppg;
        if (ProgressivePro_flag)Relax=pp_Relax->getProValue(Relax);
    }
    Attension = op->Pro(Attension);//超限处理
    Relax = op->Pro(Relax);//超限处理
    // 文档法只替换专注/放松输出，不改变原频段能量及既有算法路径。
    // 无状态，不混入PPG，也不跨多导通道共享平滑状态。
    const int attentionMode = attentionAlgorithm();
    const int relaxationMode = relaxationAlgorithm();
    if (attentionMode == 2 || relaxationMode != 0) {
        const auto state = xyshare::DocumentBandStateEstimator::evaluate(eegdata, nfft, SampleRate);
        if (attentionMode == 2) Attension = state.attention;
        if (relaxationMode == 1) Relax = state.relaxation;
        if (relaxationMode == 2) Relax = xyshare::DocumentBandStateEstimator::weightedAlphaBetaRelaxation(state);
    }
    double Fatigure = (100 - Relax) * 0.6 + 0.4 * Attension;//脑疲劳度，如果专注度和放松度做了超限处理，疲劳度就可以不用做处理


    // 结果结构内含两组大型频谱数组，在堆上构造，避免大块局部栈空间。
    auto beiStorage = std::make_unique<Base_EEG_Index>();
    auto& bei = *beiStorage;
    bei.DeltaE = DeltaE*100.0/(DeltaE+ ThetaE+ AlphaE+ BetaE+ GammaE);
    bei.ThetaE = ThetaE * 100.0 / (DeltaE + ThetaE + AlphaE + BetaE + GammaE);
    bei.LowAlphaE = LowAlphaE * 100.0 / (DeltaE + ThetaE + AlphaE + BetaE + GammaE);
    bei.HighAlphaE = HighAlphaE * 100.0 / (DeltaE + ThetaE + AlphaE + BetaE + GammaE);
    bei.AlphaE = AlphaE * 100.0 / (DeltaE + ThetaE + AlphaE + BetaE + GammaE);
    bei.LowBetaE = LowBetaE * 100.0 / (DeltaE + ThetaE + AlphaE + BetaE + GammaE);
    bei.HighBetaE = HighBetaE * 100.0 / (DeltaE + ThetaE + AlphaE + BetaE + GammaE);
    bei.BetaE = BetaE * 100.0 / (DeltaE + ThetaE + AlphaE + BetaE + GammaE);
    bei.LowGammaE = LowGammaE * 100.0 / (DeltaE + ThetaE + AlphaE + BetaE + GammaE);
    bei.HighGammaE = HighGammaE * 100.0 / (DeltaE + ThetaE + AlphaE + BetaE + GammaE);
    bei.GammaE = GammaE * 100.0 / (DeltaE + ThetaE + AlphaE + BetaE + GammaE);
    bei.Attension = Attension;
    bei.Relax = Relax;
    bei.Fatigure = Fatigure;
    double sum = 0;
    for (int i = 0; i < 100; i++)
    {
        bei.f[i] = i;
        sum += psd_i[i];  
    }
    for (int i = 0; i < 100; i++)
    {
        bei.psd[i] = psd_i[i] * 100 / sum;
    }
    bei.fftLen = 100;
    return *beiStorage; // 按原接口返回，复制到调用方结果位置；缓冲区由 RAII 释放。
}
Base_EEG_Index SingleEEGPro::ComputeBase_EEGIndex2(double* eegdata, int nfft)
{
    int fft_len = cal_fft_len(nfft);
    // 预计算常量
    double PI = 3.1415926535897932384626433832795028841971;
    const double two_pi_over_256 = 2 * PI / fft_len;
    double window_sum = 0.0;
    // 准备FFT输入数据
    std::vector<double> v81(fft_len);
    for (int i = 0; i < fft_len; ++i) {
        double window = (1.0 - cos(i * two_pi_over_256)) * 0.5; // Hanning窗口
        v81[i] = eegdata[i] * window;
        window_sum += window * window;
    }

    double normalization_factor = window_sum / fft_len;


    std::vector<double> f1(nfft);
    std::vector<double> psd(nfft);
    FFT2(v81.data(), f1.data(), psd.data(), nfft, SampleRate);
    for (int i = 0; i < fft_len; i++) {
        psd[i] = psd[i] / normalization_factor;
    }
    
    //脑电各频段能量
    double DeltaE = 0, ThetaE = 0, LowAlphaE = 0, HighAlphaE = 0, LowBetaE = 0, HighBetaE = 0, LowGammaE = 0, HighGammaE = 0;
    for (int i = 0; i < nfft; i++) {
        if (f1[i] >= 2.5 && f1[i] < 4)
            DeltaE += psd[i] * 1000;
        if (f1[i] >= 4 && f1[i] < 8)
            ThetaE += psd[i] * 5000;
        if (f1[i] >= 8 && f1[i] < 10.5)
            LowAlphaE += psd[i] * 100000;
        if (f1[i] >= 10.5 && f1[i] < 13)
            HighAlphaE += psd[i] * 100000;
        if (f1[i] >= 13 && f1[i] < 21.5)
            LowBetaE += psd[i] * 100000;
        if (f1[i] >= 21.5 && f1[i] < 30)
            HighBetaE += psd[i] * 100000;
        if (f1[i] >= 30 && f1[i] < 40)
            LowGammaE += psd[i] * 100000;
        if (f1[i] >= 40 && f1[i] < 50)
            HighGammaE += psd[i] * 100000;
    }

    std::vector<double> psd_i(100, 0.0);
    for (int i = 0; i < nfft; i++)
    {
        if (f1[i] < 100) {
            if (f1[i] < 4)
            {
                psd_i[(int)f1[i]] += psd[i] * 1000;
            }
            else if (f1[i] < 8) {
                psd_i[(int)f1[i]] += psd[i] * 5000;
            }
            else if (f1[i] < 50) {
                psd_i[(int)f1[i]] += psd[i] * 100000;
            }
            else if (f1[i] < 100)
            {
                psd_i[(int)f1[i]] += psd[i] * 100000;
            }
        }

    }
    double AlphaE = LowAlphaE + HighAlphaE;
    double BetaE = LowBetaE + HighBetaE;
    double GammaE = LowGammaE + HighGammaE;



    //double Attension = BetaE * 20.0 / AlphaE; //专注度
    double Attension = (AlphaE + BetaE) * 150 / (AlphaE + BetaE + DeltaE + ThetaE + GammaE); //专注度
    if (ProgressivePro_flag)
        Attension = pp_Attension->getProValue(Attension);//波动大处理
    //double Relax = AlphaE / (DeltaE + ThetaE) * 150.0;//放松度
    double Relax = (ThetaE + DeltaE) * 50 / (AlphaE + BetaE + DeltaE + ThetaE + GammaE);//放松度
    if (ProgressivePro_flag)
        Relax = pp_Relax->getProValue(Relax);//波动大处理
    Attension = op->Pro(Attension);//超限处理
    Relax = op->Pro(Relax);//超限处理
    // 文档法只替换专注/放松输出，不改变原频段能量及既有算法路径。
    // 无状态，不混入PPG，也不跨多导通道共享平滑状态。
    const int attentionMode = attentionAlgorithm();
    const int relaxationMode = relaxationAlgorithm();
    if (attentionMode == 2 || relaxationMode != 0) {
        const auto state = xyshare::DocumentBandStateEstimator::evaluate(eegdata, nfft, SampleRate);
        if (attentionMode == 2) Attension = state.attention;
        if (relaxationMode == 1) Relax = state.relaxation;
        if (relaxationMode == 2) Relax = xyshare::DocumentBandStateEstimator::weightedAlphaBetaRelaxation(state);
    }
    double Fatigure = (100 - Relax) * 0.6 + 0.4 * Attension;//脑疲劳度，如果专注度和放松度做了超限处理，疲劳度就可以不用做处理


    // 结果结构内含两组大型频谱数组，在堆上构造，避免大块局部栈空间。
    auto beiStorage = std::make_unique<Base_EEG_Index>();
    auto& bei = *beiStorage;
    bei.DeltaE = DeltaE;
    bei.ThetaE = ThetaE;
    bei.LowAlphaE = LowAlphaE;
    bei.HighAlphaE = HighAlphaE;
    bei.AlphaE = AlphaE;
    bei.LowBetaE = LowBetaE;
    bei.HighBetaE = HighBetaE;
    bei.BetaE = BetaE;
    bei.LowGammaE = LowGammaE;
    bei.HighGammaE = HighGammaE;
    bei.GammaE = GammaE;
    bei.Attension = Attension;
    bei.Relax = Relax;
    bei.Fatigure = Fatigure;
    double sum = 0;
    for (int i = 0; i < 100; i++)
    {
        bei.f[i] = i;
        sum += psd_i[i];
    }
    for (int i = 0; i < 100; i++)
    {
        bei.psd[i] = psd_i[i] * 100 / sum;
    }
    bei.fftLen = 100;
    return *beiStorage; // 按原接口返回，复制到调用方结果位置；缓冲区由 RAII 释放。
}