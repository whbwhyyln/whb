#pragma once
/* 公开的设备共享HRV结果类型，兼容C/C++。
 * 包含科研手环公开头文件OxBracketDeviceResearchPro_Lib.h时自动引入本文件。
 * 发布SDK时须保留include/xyshare目录结构，并将include目录加入编译器搜索路径。
 * 请勿自行复制定义、增删字段或改变对齐；其它语言绑定也须采用8字节对齐。
 * 结构体仅含固定长度数值字段，不拥有缓冲区，不需要调用库函数释放。
 * 调用前清零并设置structSize=sizeof(PPG_HRV_RESULT)；仅返回1时读取结果。
 * RR、频谱和直方图另写入调用方提供的缓冲区，下列Count为实际有效元素数。
 */
#pragma pack(push, 8)
typedef struct PPG_HRV_RESULT {
    unsigned int structSize; // 输入：本结构体字节数，用于校验调用方布局。
    int rrCount;             // 输出：rr数组有效元素数，单位ms，最多660个。
    int spectrumCount;       // 输出：frequency/power两路频谱数组各自的有效元素数。
    int histogramCount;      // 输出：histogramX/Y有效桶数，等于有效histogramCapacity。

    /* 时域指标，按下标读取：
     * [0] RR均值(ms)；[1] RR极差(ms)；[2] NN50(相邻间期差>50ms的对数)；
     * [3] pNN50(0～1的比例，显示百分数时乘100)；[4] SDNN(ms)；
     * [5] CV(%)；[6] SDSD(ms)；[7] RMSSD(ms)；[8] Psi压力指数；
     * [9] ApEn近似熵；[10] 最大心率(bpm)；[11] 最小心率(bpm)；
     * [12] 平均心率(bpm)；[13] 异常心搏计数。
     */
    double time[14];
    /* 频域指标：[0] VLF功率；[1] LF功率；[2] HF功率；[3] TP总功率；
     * [4] LF归一化值(%)；[5] HF归一化值(%)；[6] LF/HF比值。
     * 本字段是汇总指标；频谱曲线的Hz横坐标和功率纵坐标位于接口的独立输出数组。
     */
    double frequency[7];
    /* 算法评分：[0] 情绪；[1] 精神压力；[2] 抗压能力；
     * [3] 身体压力；[4] 疲劳；[5] 综合压力指数。不是物理测量单位。
     */
    double pressure[6];
    /* 自主神经相关指标：[0] 活性；[1] 平衡性；[2] 心脏稳定性。 */
    double autonomic[3];
    /* 非线性指标：[0] SD1短轴(ms)；[1] SD2长轴(ms)；
     * [2] VAI向量角度指数；[3] VLI向量长度指数。
     */
    double nonlinear[4];
} PPG_HRV_RESULT;
#pragma pack(pop)
