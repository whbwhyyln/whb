#ifndef PPGSIGQUALITY_H
#define PPGSIGQUALITY_H

// 脉搏波（PPG）信号质量评估模块（NeuroKit2 双指标移植版）
// ---------------------------------------------------------------
// 算法忠实移植自 NeuroKit2 v0.2.13 的 ppg_quality()：
//   1) templatematch : 逐拍波形与平均模板的皮尔逊相关系数（Orphanidou 2015）
//   2) ho2025 / ICI  : 主/次双检测器逐拍一致性（Ho 2025，bSQI 思路）
//   预处理          : 2 阶 Butterworth 带通 0.5-8 Hz 零相位滤波，
//                     等价 nk.ppg_clean(method="elgendi")
//   峰检测          : Elgendi 2013（次检测器）/ Charlton MSPTDfastv2（主检测器）
//
// 输入：原始脉搏波采样（未滤波、未去直流均可）
// 输出：逐采样点质量分 0~100（越大越好）及全段平均分
//
// 依赖：仅 C++11 标准库，无第三方依赖，可用于 Windows / Android / Linux
//
// 注意：本模块与 APPGPro 目录下的旧版 PpgSqi（namespace ppgsqi）是两套独立实现，
//       命名空间为 ppgsigquality，文件名为 PpgSigQuality，互不影响。
//
// 算法对照表与验证数据见同目录 README.md。
// ---------------------------------------------------------------

#include <string>
#include <vector>

namespace ppgsigquality {

/** 评估参数（默认值经过与 NeuroKit2 逐点比对校准） */
struct Params {
    int    samplingRate    = 250;    // 采样率 Hz（支持 100~1000）
    double bandLowHz       = 0.5;    // 带通下限（nk.ppg_clean elgendi）
    double bandHighHz      = 8.0;    // 带通上限
    int    filterOrder     = 2;      // Butterworth 阶数（与 scipy butter 的 order 一致，带通阶数 = 2*order）
    int    filterPadLen    = 15;     // filtfilt 端部补齐长度（sosfiltfilt 默认 3*(2*nSections+1)）
    double iciTolMs        = 50.0;   // ICI 双检测器匹配容差（Ho 2025 默认 50 ms）
    double weightTemplate  = 0.6;    // templatematch 权重
    double weightIci       = 0.4;    // ICI 权重
    double smoothWindowSec = 5.0;    // 输出平滑窗口（秒），0 = 不平滑
    bool   zeroPhaseFilter = true;   // true : filtfilt 零相位（离线分析，与 NeuroKit2 一致）
                                     // false: 单向因果滤波（实时流式，端部略有差异）
    int    minPeaks        = 4;      // 计算心率/模板所需最少峰数（nk.signal_period 要求 >3）
};

/** 评估结果 */
struct Result {
    int    nSamples        = 0;      // 输入样本数
    int    fs              = 0;
    double scoreMean       = 0.0;    // 全段平均质量 0~100（对外输出的主指标）
    double scoreTemplate   = 0.0;    // templatematch 分量均值 0~1
    double scoreIci        = 0.0;    // ICI 分量均值 0~1
    double heartRateBpm    = 0.0;    // 估计平均心率
    int    nPeaksElgendi   = 0;      // 次检测器（Elgendi）峰数
    int    nPeaksCharlton  = 0;      // 主检测器（Charlton MSPTDfastv2）峰数
    std::string status;              // "ok" / "too_short" / "too_few_peaks"

    std::vector<float> qualityTemplate;  // 每采样点 templatematch 质量（0~1）
    std::vector<float> qualityIci;       // 每采样点 ICI 质量（0 或 1）
    std::vector<float> score;            // 每采样点综合质量（0~100，越大越好）
    std::vector<int>   peaksElgendi;     // 检测到的峰位置（样本索引）
    std::vector<int>   peaksCharlton;
};

/** 质量等级（与项目 GUI 现有约定一致：<80 视为不可用） */
enum class QualityLevel { Poor, Acceptable, Good };

/** <60 Poor / 60~80 Acceptable / >=80 Good */
QualityLevel classify(double score);

/** "poor" / "acceptable" / "good" */
const char* levelName(QualityLevel level);

// ---------------------------------------------------------------- 长度约束

/** 算法可接受的最短信号长度（秒）。低于该值 assess() 返回 status="too_short"。
 *  目前为 4.0 秒（NeuroKit2 signal_cyclesegment 要求 >= 4 s）。 */
double minRequiredSeconds();

/** 对应的最短样本数（= samplingRate × 4）。samplingRate <= 0 时返回 0。 */
int minRequiredSamples(int samplingRate);

/** 建议的最短长度（秒）。要保证 templatematch 与 ICI 双指标都有效，
 *  经验值约为 320 / 心率(bpm) 秒（约 5.3 个心动周期），且不低于 4 s。
 *  工程上推荐固定使用 10 s。 */
double recommendedSeconds(double heartRateBpm);

// ---------------------------------------------------------------- 预处理 / 峰检测

/** 预处理：带通滤波清洗（等价 nk.ppg_clean(method="elgendi")）
 *  默认零相位 filtfilt；params.zeroPhaseFilter=false 时为单向因果滤波（实时流式）。 */
std::vector<double> clean(const std::vector<double>& ppg, const Params& params = Params());

/** 峰检测（等价 nk.ppg_peaks）：method = "elgendi" 或 "charlton"（大小写不敏感）。 */
std::vector<int> detectPeaks(const std::vector<double>& cleanedPpg, const Params& params,
                             const std::string& method = "elgendi");

// ---------------------------------------------------------------- 评估器

class Assessor {
public:
    /** 构造。samplingRate <= 0 或权重和 <= 0 时抛 std::invalid_argument
     *  （C 接口 PPGSigQulity_* 已捕获异常，不会外泄）。 */
    explicit Assessor(const Params& params = Params());

    /** 全段评估（离线）：输入原始 PPG 采样，返回逐点质量与总分 */
    Result assess(const std::vector<double>& ppg) const;
    Result assess(const std::vector<float>& ppg) const;

    /** 实时窗口评估：对传入缓冲区（建议 >= 10 秒，最少 4 秒）打分
     *  @param ppg   缓冲区
     *  @param score 输出综合分 0~100
     *  @return true 表示评估有效（峰数足够、status == "ok"） */
    bool assessWindow(const std::vector<double>& ppg, double& score) const;

    // ---------- 便捷参数设置（与 Sharelib 其它算法模块风格一致） ----------
    void setSampleRate(int fs);                          // 采样率 Hz
    void setSmoothWindow(double sec);                    // 输出平滑窗（s），0 = 不平滑
    void setWeights(double wTemplate, double wIci);      // 双指标权重
    void setCausalFilter(bool enable);                   // true = 单向因果滤波（实时流式）
    void setParams(const Params& p);                     // 整体替换参数
    const Params& params() const { return params_; }

private:
    Params params_;
};

}  // namespace ppgsigquality

#endif  // PPGSIGQUALITY_H
