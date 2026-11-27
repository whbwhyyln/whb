#include "xyshare/algorithms/hrv/HrvStatisticsKernel.h"
#include "HrvComputeModules.h"
#include "xyshare/algorithms/hrv/HRVParamTable.h"
#include <algorithm>
#include <fstream>
#include <iostream>
#include "xyshare/algorithms/spectral/FFTAlg.h"
#include "xyshare/core/numeric/VectorPro.h"
#include <random>



ComputeHRV::ComputeHRV(int SampleRate)
{
    this->SampleRate = SampleRate;
    HrvParameters = new double[HRVParamTable::kTableSize]();
    InitHrvParameter();
}

ComputeHRV::~ComputeHRV()
{
    delete[]HrvParameters;
}
void ComputeHRV::InitHrvParameter(void)
{
    // 初始化 HRV 年龄-性别参考参数表（HrvParameters，共 22436 个 double）。
    // 原始实现是一段约 1800 行的反编译风格状态机（goto + 大量无意义临时变量），
    // 现已还原为等价的静态数据表，展开逻辑封装在 HRVParamTable 模块中，
    // 两者展开结果已逐位比对一致。
    HRVParamTable::Build(HrvParameters, HRVParamTable::kTableSize);
}



/*
 * 计算hrv的主代码
 * @brief ComputeHRV::StartCompute
 * @param p_data_buf rr间期，在r位置嵌入rr间期，其余位置都是0的序列
 * @param dwDataLen rr间期长度
 */

void ComputeHRV::StartCompute(std::vector<int> p_data_buf)
{
    PreProRR(p_data_buf);//rr间期预处理，异常值处理
    Cal_HRV_RRInterval();//计算rr间期
    Compute_TimeIndex();//计算时域指标
    PreProRRforfftSpectrum();//频域预处理
    Compute_FFTSpectrum();//计算频谱
    Compute_FrequecyIndex();//计算频域指标
    Cal_MPIndex();//计算精神压力指标
    ComputeNonLinearIndex();//计算非线性指标
}

/*
 * 计算HRV（紧凑 RR 间期版本，不受 3 分钟限制）。
 *
 * 与 StartCompute 的区别：
 *   - StartCompute 接收「稀疏序列」：在 R 峰位置（500 采样率下）嵌入 RR 间期（ms），
 *     其余位置为 0，长度固定为 90000（即 3 分钟）；
 *   - 本函数直接接收紧凑的 RR 间期序列（ms，不含 0），长度任意，可分析任意时长。
 *
 * 内部处理：先把紧凑 RR 序列按「累计时间」还原成稀疏序列——
 *   第 i 个 RR 值对应的 R 峰位置 = round(前 i 个 RR 之和 * SampleRate / 1000)，
 *   R 峰位置处写入 RR 值（ms），其余位置填 0；
 * 再复用 StartCompute 的完整流程（预处理、时域、频域、非线性、精神压力指标），
 * 保证 RR 的处理逻辑与原实现完全一致。
 *
 * @param rr 紧凑的 RR 间期序列（ms 单位）
 */
void ComputeHRV::ComputeHRV_RR(std::vector<int> rr)
{
    int n = (int)rr.size();
    if (n <= 0)
        return;

    // 累计 RR 时长换算成采样点总数（用 long long 累加，防止长序列溢出）
    long long totalMs = 0;
    for (int i = 0; i < n; i++)
        totalMs += rr[i];
    long long totalSamples = totalMs * SampleRate / 1000;

    // 构造稀疏序列：长度 = 总采样点 + 1，默认全 0
    std::vector<int> sparse((size_t)(totalSamples + 1), 0);

    // 在每个 R 峰位置写入对应的 RR 间期（ms）
    long long cumMs = 0;
    for (int i = 0; i < n; i++)
    {
        cumMs += rr[i];
        long long pos = cumMs * SampleRate / 1000;
        if (pos >= 0 && pos < (long long)sparse.size())
            sparse[(size_t)pos] = rr[i];
    }

    StartCompute(sparse);
}

/**
* 该函数 ComputeHRV::PreProRR 的主要功能是对输入的 RR 间期数据（心率变异性分析中的关键数据）进行预处理，包括：
* 提取有效 RR 间期数据：过滤掉输入数据中的零值。
* 计算均值和标准差：用于后续异常值检测。
* 检测和替换异常值：基于统计学方法（如均值 ± 2倍标准差或 3倍标准差）标记并替换异常值。
* 进一步平滑数据：对异常值进行修正，确保数据符合心率变异性分析的要求。
* 更新原始数据：将处理后的数据写回原始数组。
* @brief ComputeHRV::PreProRR
* @param p_data_buf rr间期序列，在r位置（500采样率下的位置）嵌入rr间期（ms），其余位置都是0的序列
* @param dwDataLen rr间期长度
* @返回值 异常心跳个数
*/

void ComputeHRV::PreProRR(std::vector<int> p_data_buf)
{
    HrvPreprocessing::PreProRR(*this, p_data_buf);
}

/** 功能：计算fft之前对rr间期预处理
* 
*/
void ComputeHRV::PreProRRforfftSpectrum()
{
    HrvPreprocessing::PreProRRforfftSpectrum(*this);
}




/*
 * 计算频域指标：在功率谱上按标准频段积分，得到各频段功率。
 *
 * 频段划分（HRV 常用标准）：
 *   VLF（极低频） 0.001 ~ 0.04 Hz —— 反映极低频振荡
 *   LF （低频）   0.04  ~ 0.15 Hz —— 反映交感/迷走共同调节
 *   HF （高频）   0.15  ~ 0.4  Hz —— 反映副交感（迷走）调节
 *
 * 并进一步计算：
 *   TP     = VLF + LF + HF       总功率
 *   LFnorm = LF/(LF+HF)*100      归一化低频
 *   HFnorm = HF/(LF+HF)*100      归一化高频
 *   LFHF   = LF/HF               低高频比（交感-迷走平衡）
 */
void ComputeHRV::Compute_FrequecyIndex()
{
    HrvFrequencyDomain::Compute_FrequecyIndex(*this);
}


void ComputeHRV::Compute_TimeIndex()
{
    HrvTimeDomain::Compute_TimeIndex(*this);
}


double ComputeHRV::Cacul_Psi(const std::vector<int>& rr_buf, int rr_len)
{
    return HrvTimeDomain::Cacul_Psi(*this, rr_buf, rr_len);
}

double ComputeHRV::Cacul_Apen(int rr_len,  const std::vector<int>& rr_buf)
{
    return HrvTimeDomain::Cacul_Apen(*this, rr_len, rr_buf);
}

/**函数功能： RR 间期数据进行线性插值拟合，填补缺失值（零值），生成一个连续的、拟合后的 RR 间期数据数组
* 
*/
void ComputeHRV::fit_rr()
{
    HrvPreprocessing::fit_rr(*this);
}

/** 对rr间期进行重采样，RR间期重采样频率设置为2hz
* 500-250,1000-500,250-125,100-50,前面代表着信号采样率，后面代表着间隔点数，说明是每隔半秒取一个点，重采样频率也就是2
*/
void ComputeHRV::ResampleRR()
{
    HrvPreprocessing::ResampleRR(*this);
}
/*
* 计算fft需要的点数
*/
int ComputeHRV::cal_fft_len(int len)
{
    return HrvFrequencyDomain::cal_fft_len(*this, len);
}

/*
* 去趋势去均值处理
*/
void ComputeHRV::PreprocessResampleRR()
{
    HrvPreprocessing::PreprocessResampleRR(*this);
}

/*
 * 频域分析：对去趋势、去均值后的重采样 RR 序列做加窗 FFT，得到归一化功率谱。
 *
 * 流程：
 *   1. FFT 点数取不大于数据长度的最大 2 次幂（cal_fft_len）；
 *   2. 用 Hann 窗对信号加窗，抑制频谱泄漏，并累加窗口能量用于归一化；
 *   3. 调用 FFT2 得到频谱与功率谱，再按窗口能量归一化；
 *   4. 仅保留单边谱前半段（Nyquist 频率以下）写入 hrvIndex.freq。
 */
void ComputeHRV::Compute_FFTSpectrum()
{
    HrvFrequencyDomain::Compute_FFTSpectrum(*this);
}

/*
* 计算自主神经系统活性
*/
double ComputeHRV::Cal_TpScore(double tp, int age, int gender)
{
    return HrvMentalPressure::Cal_TpScore(*this, tp, age, gender);
}

double ComputeHRV::Cal_MsiScore(double ratio, int age, int gender)
{
    return HrvMentalPressure::Cal_MsiScore(*this, ratio, age, gender);
}

double ComputeHRV::CalSdnnScore(double sdnn, int age, int gender)
{
    return HrvMentalPressure::CalSdnnScore(*this, sdnn, age, gender);
}

double ComputeHRV::CalPsiScore(double psi, int age, int gender)
{
    return HrvMentalPressure::CalPsiScore(*this, psi, age, gender);
}

double ComputeHRV::CalLfScore(double lf, int age, int gender)
{
    return HrvMentalPressure::CalLfScore(*this, lf, age, gender);
}

double ComputeHRV::CalHfScore(double hf, int age, int gender)
{
    return HrvMentalPressure::CalHfScore(*this, hf, age, gender);
}

double ComputeHRV::CalHrtstate(double mean_hrt, int age, int gender)
{
    return HrvMentalPressure::CalHrtstate(*this, mean_hrt, age, gender);
}

double ComputeHRV::Cal_TotolScore(double psiscore, double sdnnscore, double msiscore)
{
    return HrvMentalPressure::Cal_TotolScore(*this, psiscore, sdnnscore, msiscore);
}

double ComputeHRV::Cal_ANSBalance(double lfnorm, int age, int gender)
{
    return HrvMentalPressure::Cal_ANSBalance(*this, lfnorm, age, gender);
}

double ComputeHRV::Cacul_Emotion(double lfhf)
{
    return HrvMentalPressure::Cacul_Emotion(*this, lfhf);
}

void ComputeHRV::SetUserInfo(int age, int sex)
{
    this->age = age;
    this->gender = sex;
}
void ComputeHRV::Cal_MPIndex()
{
    HrvMentalPressure::Cal_MPIndex(*this);
}

void ComputeHRV::Cal_HistogramData(int* HistogramXData, int* HistogramYData, int IntervalNum)
{
    HrvPreprocessing::Cal_HistogramData(*this, HistogramXData, HistogramYData, IntervalNum);
}

//int ComputeHRV::Cal_HRV_RRInterval(int* RR) 是被下面无指针版本取代的旧接口，已删除。

void ComputeHRV::Cal_HRV_RRInterval()
{
    HrvPreprocessing::Cal_HRV_RRInterval(*this);
}

/*
 * 计算非线性指标（基于相邻 RR 间期的 Poincaré 散点分析）。
 *
 * 对每一对相邻 RR (RR[i], RR[i+1])：
 *   - 短轴 SD1 = |RR[i] - RR[i+1]| / √2，反映短期变异；
 *   - 长轴 SD2 = (RR[i] + RR[i+1]) / √2，反映长期变异。
 * 这里 SD1/SD2 取各自投影序列的极差（max - min），而非标准差，与原实现一致。
 *
 * 同时计算两个向量指标：
 *   - VAI（向量角度指数）= 相邻 RR 差绝对值的均值；
 *   - VLI（向量长度指数）= 相邻 RR 向量长度序列的标准差。
 */
void ComputeHRV::ComputeNonLinearIndex()
{
    HrvNonlinear::ComputeNonLinearIndex(*this);
}

HRVIndex ComputeHRV::getResult()
{
    return hrvIndex;
}
int ComputeHRV::getRandNum(int fromNum, int toNum)
{
    std::random_device rd;  // 随机设备，用于生成种子
    std::mt19937 gen(rd()); // 使用Mersenne Twister引擎 
    std::uniform_int_distribution<> dis(fromNum, toNum); // 定义均匀分布范围 

    int random_num = dis(gen); // 生成随机数 
    return random_num;
}

