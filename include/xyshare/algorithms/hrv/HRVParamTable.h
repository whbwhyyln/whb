#pragma once

// HRV 年龄-性别参考参数表
//
// 这些中值是原始算法内置的常模：按「年龄 x 性别」给出各项 HRV 指标的参考中值，
// 评分时再按每个指标固定的离散度展开成 5 个分位点（见 HRVParamTable.cpp 的 Build）。
//
// 原始实现是一段约 1800 行的反编译风格状态机（v8 循环 + goto + 大量 v1/v2/var_18 临时变量），
// 这里被还原成等价的静态数据表；展开结果已与原始实现做过逐位比对，数值完全一致。

namespace HRVParamTable
{
    /// 常模表覆盖的年龄范围
    constexpr int kMinAge = 5;
    constexpr int kMaxAge = 124;

    /// 每个年龄在展开表中占的槽位数
    constexpr int kSlotsPerAge = 10;

    /// 展开表覆盖 5..124 岁共 120 个年龄槽
    constexpr int kAgeSlotCount = 120;

    /// 80 岁（含）以上共用同一行常模，因此只保存 5..80 岁共 76 行
    constexpr int kRowCount = 76;
    constexpr int kLastDistinctAge = kMinAge + kRowCount - 1;   // 80

    /// 展开后的运行时查找表大小（与原实现保持一致）
    constexpr int kTableSize = 22436;

    // 各指标在展开表中的基准偏移。实际下标 = 基准偏移 + kSlotsPerAge * (年龄 - kMinAge) + 档位*2
    // 每个指标占 5 个分位点，档位 0..4 对应下标 +0/+2/+4/+6/+8（沿用原实现的偶数槽布局）。
    constexpr int kBaseHrtG0   = 30;   ///< 平均心率（性别 0）
    constexpr int kBaseHrtG1   = 1230;   ///< 平均心率（性别 1）
    constexpr int kBaseSdnnG0  = 2430;   ///< SDNN（性别 0）
    constexpr int kBaseSdnnG1  = 3630;   ///< SDNN（性别 1）
    constexpr int kBasePsiG0   = 4830;   ///< 身体压力指数（性别 0）
    constexpr int kBasePsiG1   = 6030;   ///< 身体压力指数（性别 1）
    constexpr int kBaseMsiG0   = 7230;   ///< 精神压力指数（性别 0）
    constexpr int kBaseMsiG1   = 8430;   ///< 精神压力指数（性别 1）
    constexpr int kBaseTpG0    = 9630;   ///< 总功率（性别 0）
    constexpr int kBaseTpG1    = 10830;   ///< 总功率（性别 1）
    constexpr int kBaseLfG0    = 14430;   ///< 低频功率（性别 0）
    constexpr int kBaseLfG1    = 15630;   ///< 低频功率（性别 1）
    constexpr int kBaseHfG0    = 16830;   ///< 高频功率（性别 0）
    constexpr int kBaseHfG1    = 18030;   ///< 高频功率（性别 1）
    constexpr int kBaseResG0   = 12030;   ///< 未使用（性别 0）
    constexpr int kBaseResG1   = 13230;   ///< 未使用（性别 1）
    constexpr int kBaseAnsG0   = 19230;   ///< 自主神经平衡分位点（ansG0）
    constexpr int kBaseAnsG1   = 20430;   ///< 自主神经平衡分位点（ansG1）

    /// 某个年龄一行的常模中值
    ///
    /// 后缀 G0 / G1 对应性别编号 0 / 1（与 ComputeHRV::SetUserInfo 的 sex 参数一致）。
    struct AgeRow
    {
        double hrtG0, hrtG1;                 ///< 平均心率
        double sdnnG0, sdnnG1;               ///< SDNN（RR 间期标准差）
        double psiG0, psiG1;                 ///< 身体压力指数（自然对数域）
        double msiG0, msiG1;                 ///< 精神压力指数（自然对数域）
        double tpG0, tpG1;                   ///< 总功率（自然对数域）
        double lfG0, lfG1;                   ///< 低频功率（自然对数域）
        double hfG0, hfG1;                   ///< 高频功率（自然对数域）
        double ansG0, ansG1;                 ///< 自主神经平衡（归一化低频）
        double reservedG0, reservedG1;       ///< 原算法会计算但从未读取的两组值，保留以保证展开结果一致
    };

    /// 常模表本体，下标 = 年龄 - kMinAge
    extern const AgeRow kAgeRows[kRowCount];

    /// 年龄 -> 常模表行下标（超出范围时裁剪到端点）
    int AgeRowIndex(int age);

    /// 把常模中值展开成运行时的分位点查找表
    /// @param[out] outTable 长度不小于 kTableSize 的 double 数组
    /// @param      tableSize outTable 的实际长度
    void Build(double* outTable, int tableSize);

} // namespace HRVParamTable
