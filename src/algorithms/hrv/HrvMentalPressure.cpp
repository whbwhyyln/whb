#include "HrvComputeModules.h"
#include "xyshare/algorithms/hrv/HRVParamTable.h"
#include "xyshare/algorithms/spectral/FFTAlg.h"
#include "xyshare/core/numeric/VectorPro.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace
{

// 读取给定年龄/性别下某组 HRV 指标的分位点。base0/base1 分别是性别 0/1 的
// 基准偏移（取值见 HRVParamTable.h 里的 kBase* 常量，如 kBaseTpG0/kBaseTpG1）。
// 下标布局沿用原算法：每个年龄占 10 个槽位，某一个指标在槽内占 +0/+2/+4/+6/+8
// 五个偶数档位，其中 +4 为中位数。评分时只用到最低/较低/较高/最高四档。
void LoadQuantiles(const double* table, int age, int gender,
                   int base0, int base1,
                   double& A, double& B, double& C, double& D)
{
    int ageIndex = age - 5;
    int baseIndex = gender ? base1 : base0;
    const double* p = table + 10 * ageIndex + baseIndex;
    A = p[0];   // 最低分位点
    B = p[2];   // 较低分位点
    C = p[6];   // 较高分位点
    D = p[8];   // 最高分位点（中位数档 +4 不参与本评分）
}

// 按 4 个升序分位点把指标值线性映射为 0..100 的百分制得分。
// A <= B <= C <= D，区间依次对应 0..20、20..40、40..60、60..80、80..100。
// 返回未裁剪上限的原始得分（可能略微超过 100），是否裁剪由调用方决定。
// 为与原实现逐位一致，这里刻意保留两处「反常」写法：
//  1) 第二段以 "0.0 + ..." 开头，把 -0.0 归一化为 +0.0（负输入取整后可能得到 -0.0）；
//  2) 最后一段分母写 "D + maxDiff - D"（而非直接 maxDiff），维持原浮点运算顺序。
double QuantileScore(double value, double A, double B, double C, double D)
{
    double diff1 = fabs(C - B);
    double diff2 = fabs(D - C);
    double diff3 = fabs(B - A);
    double maxDiff = std::max({ diff1, diff2, diff3 });
    double lowerBound = std::max(A - maxDiff, 0.0);

    if (value < lowerBound)
        return 0.0;
    if (value < A)
        return 0.0 + (value - lowerBound) / (A - lowerBound) * 20.0;
    if (value < B)
        return 20.0 + (value - A) / (B - A) * 20.0;
    if (value < C)
        return 40.0 + (value - B) / (C - B) * 20.0;
    if (value < D)
        return 60.0 + (value - C) / (D - C) * 20.0;
    return 80.0 + (value - D) / (D + maxDiff - D) * 20.0;
}

// 得分上限裁剪到 100
double Clamp100(double score)
{
    return score > 100.0 ? 100.0 : score;
}

} // namespace
// HrvMentalPressure: preserve the original arithmetic and iteration order for result parity.

double HrvMentalPressure::Cal_TpScore(ComputeHRV& h, double tp, int age, int gender)
{
    auto& HrvParameters = h.HrvParameters;

    // 计算 tp 的自然对数（保留连续值，避免量化造成得分跳变）
    double value = log(tp);

    double paramA, paramB, paramC, paramD;
    LoadQuantiles(HrvParameters, age, gender,
                  HRVParamTable::kBaseTpG0, HRVParamTable::kBaseTpG1,
                  paramA, paramB, paramC, paramD);
    return Clamp100(QuantileScore(value, paramA, paramB, paramC, paramD));
}

double HrvMentalPressure::Cal_MsiScore(ComputeHRV& h, double ratio, int age, int gender)
{
    auto& HrvParameters = h.HrvParameters;

    // 精神压力指数不做对数变换，直接使用连续比值（避免量化造成得分跳变）
    double value = ratio;

    double paramA, paramB, paramC, paramD;
    LoadQuantiles(HrvParameters, age, gender,
                  HRVParamTable::kBaseMsiG0, HRVParamTable::kBaseMsiG1,
                  paramA, paramB, paramC, paramD);
    return Clamp100(QuantileScore(value, paramA, paramB, paramC, paramD));
}

double HrvMentalPressure::CalSdnnScore(ComputeHRV& h, double sdnn, int age, int gender)
{
    auto& HrvParameters = h.HrvParameters;

    // SDNN 的评分规则与其它指标不同（源自一段反编译逻辑），这里做等价还原：
    // 分位点差值的首项按 |A - 0| 参与比较，最终得分会除以 1.2 并设置 2 分下限。

    // 年龄裁剪到常模表范围 [5, 80]，再映射为 0 起始下标
    int ageIndex = age;
    if (ageIndex > 80) ageIndex = 80;
    if (ageIndex < 5)  ageIndex = 5;
    ageIndex -= 5;

    // 读取 SDNN 的 4 个分位点（最低 / 较低 / 较高 / 最高）
    int baseIndex = gender ? HRVParamTable::kBaseSdnnG1 : HRVParamTable::kBaseSdnnG0;
    double paramA = HrvParameters[10 * ageIndex + baseIndex + 0];
    double paramB = HrvParameters[10 * ageIndex + baseIndex + 2];
    double paramC = HrvParameters[10 * ageIndex + baseIndex + 6];
    double paramD = HrvParameters[10 * ageIndex + baseIndex + 8];

    // 相邻分位点差值的最大值（首项为 |A|），以及下/上两端边界
    double maxDiff = std::max({ fabs(paramA), fabs(paramB - paramA),
                                fabs(paramC - paramB), fabs(paramD - paramC) });
    double lowerBound = std::max(paramA - maxDiff, 0.0);
    double upperExtent = maxDiff + paramD;

    // SDNN 直接使用连续值（避免取整造成得分跳变）
    double value = sdnn;

    // 根据落点确定分段线性的下界、上界与基础分
    double lower, upper, baseScore;
    if (value < lowerBound) {
        lower = lowerBound; value = lowerBound; upper = paramA; baseScore = 0.0;
    } else if (value < paramA) {
        lower = lowerBound; upper = paramA; baseScore = 0.0;
    } else if (value < paramB) {
        lower = paramA; upper = paramB; baseScore = 20.0;
    } else if (value < paramC) {
        lower = paramB; upper = paramC; baseScore = 40.0;
    } else if (value < paramD) {
        lower = paramC; upper = paramD; baseScore = 60.0;
    } else if (value < upperExtent) {
        lower = paramD; upper = upperExtent; baseScore = 80.0;
    } else {
        // 超出上端边界：原逻辑将值钳到上端，等价于按 100 分封顶（120 / 1.2）
        lower = paramD; value = upperExtent; upper = upperExtent; baseScore = 100.0;
    }

    double result = (value - lower == 0.0)
                    ? baseScore
                    : (value - lower) / (upper - lower) * 20.0 + baseScore;

    result = result / 1.2;
    if (result < 2.0)
        result = 2.0;
    return result;
}

double HrvMentalPressure::CalPsiScore(ComputeHRV& h, double psi, int age, int gender)
{
    auto& HrvParameters = h.HrvParameters;

    // 身体压力指数直接使用连续值评分（避免取整造成得分跳变）
    double value = psi;

    double paramA, paramB, paramC, paramD;
    LoadQuantiles(HrvParameters, age, gender,
                  HRVParamTable::kBasePsiG0, HRVParamTable::kBasePsiG1,
                  paramA, paramB, paramC, paramD);
    return Clamp100(QuantileScore(value, paramA, paramB, paramC, paramD));
}

double HrvMentalPressure::CalLfScore(ComputeHRV& h, double lf, int age, int gender)
{
    auto& HrvParameters = h.HrvParameters;

    // 计算 lf 的自然对数（保留连续值，避免量化造成得分跳变）
    double value = log(lf);

    double paramA, paramB, paramC, paramD;
    LoadQuantiles(HrvParameters, age, gender,
                  HRVParamTable::kBaseLfG0, HRVParamTable::kBaseLfG1,
                  paramA, paramB, paramC, paramD);
    return Clamp100(QuantileScore(value, paramA, paramB, paramC, paramD));
}

double HrvMentalPressure::CalHfScore(ComputeHRV& h, double hf, int age, int gender)
{
    auto& HrvParameters = h.HrvParameters;

    // 计算 hf 的自然对数（保留连续值，避免量化造成得分跳变）
    double value = log(hf);

    double paramA, paramB, paramC, paramD;
    LoadQuantiles(HrvParameters, age, gender,
                  HRVParamTable::kBaseHfG0, HRVParamTable::kBaseHfG1,
                  paramA, paramB, paramC, paramD);
    return Clamp100(QuantileScore(value, paramA, paramB, paramC, paramD));
}

double HrvMentalPressure::CalHrtstate(ComputeHRV& h, double mean_hrt, int age, int gender)
{
    auto& HrvParameters = h.HrvParameters;

    // 平均心率直接使用连续值评分（该指标不裁剪 100 上限，与原实现一致）
    double value = mean_hrt;

    double paramA, paramB, paramC, paramD;
    LoadQuantiles(HrvParameters, age, gender,
                  HRVParamTable::kBaseHrtG0, HRVParamTable::kBaseHrtG1,
                  paramA, paramB, paramC, paramD);
    return QuantileScore(value, paramA, paramB, paramC, paramD);
}

double HrvMentalPressure::Cal_TotolScore(ComputeHRV& h, double psiscore, double sdnnscore, double msiscore)
{

    // 压力总分：由身体压力、抗压能力、精神压力三项加权合成
    double result = 100.0 - ((100.0 - psiscore) * 3.0 + sdnnscore * 6.0 + 100.0 - msiscore) / 10.0;
    return result;
}

double HrvMentalPressure::Cal_ANSBalance(ComputeHRV& h, double lfnorm, int age, int gender)
{
    auto& HrvParameters = h.HrvParameters;

    // 自主神经平衡性评分。注意：原算法固定使用性别 0 的常模（传入的 gender 被
    // 覆盖为 0），因此下面省略了原始实现中永远不会执行的性别 1 分支。
    gender = 0;

    // 年龄裁剪到常模表范围 [5, 80]，再映射为 0 起始下标
    if (age > 80) age = 80;
    if (age < 5)  age = 5;
    age -= 5;

    const int base = HRVParamTable::kBaseAnsG0;          // 自主神经平衡（性别 0）基准偏移
    double mid = HrvParameters[10 * age + base + 4];     // 中位数档

    if (lfnorm > mid)
    {
        // 高于中点：按 mid / mid+10 / mid+20 三档做 0..100..150 的递增评分
        double mid10 = HrvParameters[10 * age + base + 6];
        double mid20 = HrvParameters[10 * age + base + 8];
        double value = (double)(int)(lfnorm * 10.0 + 0.5) / 10.0;  // 四舍五入到一位小数

        double lower, upper, baseScore;
        if (value < mid) {
            lower = value;  upper = mid;    baseScore = 0.0;
        } else if (value <= mid10) {
            lower = mid;    upper = mid10;  baseScore = 0.0;
        } else if (value <= mid20) {
            lower = mid10;  upper = mid20;  baseScore = 50.0;
        } else if (value <= 100.0) {
            lower = mid20;  upper = 100.0;  baseScore = 100.0;
        } else {
            // value > 100：原逻辑得到 200 后被「>=150 即返回 150」拦截，等价于直接返回 150
            return 150.0;
        }

        double result = (value - lower == 0.0)
                        ? baseScore
                        : (value - lower) / (upper - lower) * 50.0 + baseScore;

        if (result >= 150.0) return 150.0;
        if (result <= 0.0)   result = 0.0;
        return 100.0 - result / 1.5;
    }

    // 不高于中点：按 mid / (2/3*mid-3.7) / (mid/3) 三档做递减评分
    double mid2 = HrvParameters[10 * age + base + 2];    // 2/3*mid - 3.7
    double lo3  = HrvParameters[10 * age + base + 0];    // mid/3

    double lower, upper, baseScore;
    if (lfnorm > mid2) {
        upper = mid;  lower = mid2;  baseScore = 0.0;
    } else if (lfnorm >= lo3) {
        upper = mid2; lower = lo3;   baseScore = 50.0;
    } else if (lfnorm >= 0.0) {
        upper = lo3;  lower = 0.0;   baseScore = 100.0;
    } else {
        upper = 0.0;  lower = lfnorm; baseScore = 150.0;   // 结果 200 → 下方被拦截为 0
    }

    double result = (upper - lfnorm == 0.0)
                    ? baseScore
                    : (upper - lfnorm) / (upper - lower) * 50.0 + baseScore;

    if (result >= 150.0) return 0.0;
    if (result <= 0.0)   result = 0.0;
    if (result >= 200.0) result -= 200.0;   // 原实现保留的保险分支，实际不可达
    return 100.0 - result / 1.5;
}

double HrvMentalPressure::Cacul_Emotion(ComputeHRV& h, double lfhf)
{

    double res;
    if (lfhf <= 0.6666)
    {
        //迷走神经兴奋
        res = 100 * lfhf / 2;
    }
    else if (lfhf >= 1.5)
    {
        //交感神经兴奋
        if (lfhf > 11.5)
            lfhf = 11.5;
        res = 100 * (0.03 * lfhf + 0.655);
    }
    else
    {
        res = 100 * (4 * lfhf + 0.3) / 9;
    }
    return res;
}

void HrvMentalPressure::Cal_MPIndex(ComputeHRV& h)
{
    auto& age = h.age;
    auto& gender = h.gender;
    auto& hrvIndex = h.hrvIndex;

    if (age < 5)
        age = 5;
    if (age > 80)
        age = 80;

    double TP = hrvIndex.freq.TP;
    double LF = hrvIndex.freq.LF;
    double HF = hrvIndex.freq.HF;
    double LFHFRatio = hrvIndex.freq.LFHF;
    double LFNorm = hrvIndex.freq.LFnorm;
    double HFNorm = hrvIndex.freq.HFnorm;

    double sdnn = hrvIndex.time.RR_SDNN;
    double psi = hrvIndex.time.Psi;

    // Blend scores on the same signal. Keep the legacy path exact for other devices.
    static constexpr int referenceAge = 40;
    const double ageWeight = h.ageScoringWeight;
    const auto blendByAge = [age, gender, ageWeight, &h](auto score, double value) {
        const double ageAdjusted = (h.*score)(value, age, gender);
        if (ageWeight == 1.0 || age == referenceAge) return ageAdjusted;
        const double reference = (h.*score)(value, referenceAge, gender);
        return reference + ageWeight * (ageAdjusted - reference);
    };

    const double TPScore = blendByAge(&ComputeHRV::Cal_TpScore, TP);
    const double ANSBalance = blendByAge(&ComputeHRV::Cal_ANSBalance, LFNorm);
    const double emotionScore = h.Cacul_Emotion(LFHFRatio);
    const double HfScore = blendByAge(&ComputeHRV::CalHfScore, HF);
    const double MsiScore = blendByAge(&ComputeHRV::Cal_MsiScore, LFHFRatio);
    const double SdnnScore = blendByAge(&ComputeHRV::CalSdnnScore, sdnn);
    const double PsiScore = blendByAge(&ComputeHRV::CalPsiScore, psi);
    const double LfScore = blendByAge(&ComputeHRV::CalLfScore, LF);
    const double TotolScore = h.Cal_TotolScore(PsiScore, SdnnScore, MsiScore);

    hrvIndex.mp.tpScore = TPScore;
    hrvIndex.mp.AnsScore = ANSBalance;
    hrvIndex.mp.EmotionScore = emotionScore;
    hrvIndex.mp.hfScore = HfScore;
    hrvIndex.mp.MsiScore = MsiScore;
    hrvIndex.mp.SdnnScore = SdnnScore;
    hrvIndex.mp.PsiScore = PsiScore;
    hrvIndex.mp.lfScore = LfScore;
    hrvIndex.mp.TotalScore = TotolScore;
}
