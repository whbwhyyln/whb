#pragma once
#include <stdint.h>
#include "xyshare/algorithms/ppg/PpgHrvResult.h"
#if defined(_WIN32)
#define SINGLE_HANDLE_API __declspec(dllexport)
#else
#define SINGLE_HANDLE_API __attribute__((visibility("default")))
#endif
#ifdef __cplusplus
extern "C" {
#endif
typedef uint64_t SingleEegHandle;
/** @return 非零独立设备句柄，失败返回 0。 */
SINGLE_HANDLE_API SingleEegHandle SingleEeg_Create(void);
/** @param[in] handle 待销毁句柄。成功返回 1，无效或已销毁返回 0。 */
SINGLE_HANDLE_API int SingleEeg_Destroy(SingleEegHandle handle);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 设置实时脑电分析是否抑制眼电伪迹。
 * @param[in] enabled 0 关闭，1 开启。Init 后默认开启。
 * @return 1 成功，0 表示未初始化或参数无效，-1 表示高级接口关闭。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_setEegOcularRemoval(SingleEegHandle handle, int enabled);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 查询实时脑电分析的去眼电开关。
 * @return 1 开启，0 关闭，-1 表示未初始化或高级接口关闭。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getEegOcularRemoval(SingleEegHandle handle);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取最近一次 setStart 后的全程去眼电脑电。
 * @param[out] output 调用方分配的 double 数组，单位 μV，采样率 250 Hz。脱落样点为 NaN。查询容量时传 NULL。
 * @param[in] capacity output 可容纳的 double 元素数。查询容量时传 0。
 * @return 非负值为所需或实际写入的点数。-2 容量不足且不写入，-1 参数无效或未初始化，-4 内部处理失败。
 * @note 先以 (NULL, 0) 查询点数，再分配数组读取。建议停帧后、Close 前串行调用。实时开关关闭时本接口仍输出离线去眼电结果。
 */
SINGLE_HANDLE_API int SingleEeg_getProcessedEeg(SingleEegHandle handle, double* output, int capacity);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取与 getProcessedEeg 对应的疑似眼电区间。
 * @param[out] starts int 数组，区间起点，包含该点。与 ends 同时传 NULL 可查询容量。
 * @param[out] ends int 数组，区间终点，不包含该点。
 * @param[in] capacity 两个数组各自的元素容量，单位为区间数。查询容量时传 0。
 * @return 非负值为所需或实际写入的区间数。-2 容量不足且不写入，-1 参数无效、未初始化或高级接口关闭，-4 内部处理失败。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getEegOcularIntervals(SingleEegHandle handle, int* starts, int* ends, int capacity);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 设置旧版组合脑状态模式。
 * @param[in] mode 0 恢复原有组合，1 两项均用文档频段占比法，2 专注度沿用模式 1、放松度用加权法。
 * @return 1 成功，0 模式无效，-1 未初始化或高级接口关闭。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_setBrainStateAlgorithm(SingleEegHandle handle, int mode);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取最近一次设置的旧版组合模式。
 * @return 0、1 或 2 为组合模式，-1 表示未初始化或高级接口关闭。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getBrainStateAlgorithm(SingleEegHandle handle);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 解码一帧实时数据，输出脉搏波、脑电和设备状态。
 * @param[in] data 完整实时帧，帧头为 0xFF、0xF2。BLE 分包和粘包由调用方处理。
 * @param[in] dataLen 输入数据长度，单位字节，必须为 186。
 * @param[out] PPGWave 至少 20 个 double，红外 PPG，单位 mV。
 * @param[out] APPGWave 至少 20 个 double。原始模式输出红光 PPG（mV），滤波模式输出加速度脉搏波。
 * @param[out] EEGWave 至少 20 个 double，脑电，单位 μV。
 * @param[out] p 至少 3 个 double。[0] 为设备电量原始值，[1] 为电极状态码（0 接触，非 0 脱落），[2] 为本帧皮温（°C）。
 * @return 无返回值。
 * @note 先 Init 并在开始采集时调用 setStart。各指针均须有效。采样率 250 Hz。同一帧在两个实时解码接口中只选一个。帧长或帧头不匹配时不写输出。 波形模式由 setWaveShow 设置。
 */
SINGLE_HANDLE_API void SingleEeg_TransData(SingleEegHandle handle, unsigned char* data, int dataLen, double* PPGWave, double* APPGWave, double* EEGWave, double* p);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 解码一帧实时数据，分别输出红光、红外、脑电、皮温和设备状态。
 * @param[in] data 完整实时帧，帧头为 0xFF、0xF2。BLE 分包和粘包由调用方处理。
 * @param[in] dataLen 输入数据长度，单位字节，必须为 186。
 * @param[out] PPGWave 至少 20 个 double，红光 PPG，单位 mV。
 * @param[out] APPGWave 至少 20 个 double，红外 PPG，单位 mV。
 * @param[out] EEGWave 至少 20 个 double，脑电，单位 μV。
 * @param[out] tempWave 至少 20 个 double，平滑后的皮温，单位 °C。
 * @param[out] index 至少 3 个 double。[0] 为设备电量原始值，[1] 为电极状态码（0 接触，非 0 脱落），[2] 为本帧皮温（°C）。
 * @return 无返回值。
 * @note 先 Init 并在开始采集时调用 setStart。各指针均须有效。采样率 250 Hz。同一帧在两个实时解码接口中只选一个。帧长或帧头不匹配时不写输出。 PPG 和脑电遵循各自的输出滤波开关。
 */
SINGLE_HANDLE_API void SingleEeg_TransData2(SingleEegHandle handle, unsigned char* data, int dataLen, double* PPGWave, double* APPGWave, double* EEGWave, double* tempWave, double* index);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 解码一个历史文件采样块，返回三路原始波形。
 * @param[in] data 无帧头的 90 字节采样块。前 60 字节交错保存红外和红光（每路每点 3 字节，红外在前），后 30 字节为脑电。
 * @param[in] dataLen 采样块长度，单位字节，应传 90。实现固定读取 90 字节，调用方须校验实际缓冲区长度。
 * @param[out] IR_PPGWave 至少 10 个 double，原始红外 PPG，单位 mV。
 * @param[out] Red_PPGWave 至少 10 个 double，原始红光 PPG，单位 mV。
 * @param[out] EEGWave 至少 10 个 double，原始脑电，单位 μV。
 * @return 无返回值。
 * @note 调用前先 Init，所有指针须有效。调用方负责读取文件和切分采样块。实时帧使用 TransData 或 TransData2。
 */
SINGLE_HANDLE_API void SingleEeg_TransData_File(SingleEegHandle handle, unsigned char* data, int dataLen, double* IR_PPGWave, double* Red_PPGWave, double* EEGWave);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 设置 PPG 分析和血压估算使用的用户资料。
 * @param[in] age 年龄，单位岁，有效范围 1～120。
 * @param[in] sex 性别编码，0 男，1 女。
 * @return 无返回值。
 * @note Init 后、分析前设置。未初始化或资料无效时保留原状态。setStart 保留资料。
 */
SINGLE_HANDLE_API void SingleEeg_SetUserInfo(SingleEegHandle handle, int age, int sex);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 开始新一轮采集和指标计算，清空上一轮缓存。
 * @return 无返回值。
 * @note 先调用 Init。保留用户资料和已设置的算法模式。
 */
SINGLE_HANDLE_API void SingleEeg_setStart(SingleEegHandle handle);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 独立设置单导专注度算法。
 * @param[in] mode 0 原有算法，1 单导实验评分 V1，2 文档频段占比法。
 * @return 1 成功，0 未初始化或模式无效，-1 高级接口关闭。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_setAttentionAlgorithm(SingleEegHandle handle, int mode);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取实际生效的专注度模式。
 * @return 0、1 或 2 为当前模式，-1 表示未初始化或高级接口关闭。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getAttentionAlgorithm(SingleEegHandle handle);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 独立设置单导放松度算法。
 * @param[in] mode 0 原有算法，1 文档频段占比法，2 α 占比与 α/β 加权法。
 * @return 1 成功，0 未初始化或模式无效，-1 高级接口关闭。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_setRelaxationAlgorithm(SingleEegHandle handle, int mode);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取实际生效的放松度模式。
 * @return 0、1 或 2 为当前模式，-1 表示未初始化或高级接口关闭。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getRelaxationAlgorithm(SingleEegHandle handle);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 选择 TransData 的显示波形模式。
 * @param[in] b 0 原始，1 滤波显示。
 * @return 无返回值。
 * @note Init 后调用。TransData2 的通道顺序固定，按独立输出滤波配置处理。
 */
SINGLE_HANDLE_API void SingleEeg_setWaveShow(SingleEegHandle handle, int b);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 设置 PPG 显示输出低通滤波。
 * @param[in] enabled 0 关闭，非 0 开启。默认开启。
 * @param[in] cutoffHz 低通截止频率，单位 Hz，须满足 0 < cutoffHz < 125。默认 5 Hz。
 * @return 1 成功，0 表示未初始化或参数无效。
 * @note 关闭时也应传入有效频率。只影响采用显示滤波的波形输出。
 */
SINGLE_HANDLE_API int SingleEeg_setPPGOutputLowPass(SingleEegHandle handle, int enabled, float cutoffHz);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 设置 PPG 显示输出高通滤波。
 * @param[in] enabled 0 关闭，非 0 开启。默认开启。
 * @param[in] cutoffHz 高通截止频率，单位 Hz，须满足 0 < cutoffHz < 125。默认 0.1 Hz。
 * @return 1 成功，0 表示未初始化或参数无效。
 * @note 关闭时也应传入有效频率。只影响采用显示滤波的波形输出。
 */
SINGLE_HANDLE_API int SingleEeg_setPPGOutputHighPass(SingleEegHandle handle, int enabled, float cutoffHz);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 设置脑电显示输出带通滤波。
 * @param[in] enabled 0 关闭，非 0 开启。默认开启。
 * @param[in] lowHz 带通下限，单位 Hz，默认 3。
 * @param[in] highHz 带通上限，单位 Hz，默认 40。
 * @return 1 成功，0 表示未初始化或参数无效。
 * @note 开关关闭时也须满足 0 < lowHz < highHz < 125。只影响采用显示滤波的波形输出。
 */
SINGLE_HANDLE_API int SingleEeg_setEEGOutputBandPass(SingleEegHandle handle, int enabled, float lowHz, float highHz);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取 PPG 估算血压。
 * @param[out] bp 至少 2 个 unsigned char。[0] 为收缩压，[1] 为舒张压，单位 mmHg。
 * @return 无返回值。
 * @note 初始化并输入有效 PPG 后读取。脱落时输出 0。
 */
SINGLE_HANDLE_API void SingleEeg_GetBloodPressure(SingleEegHandle handle, unsigned char * bp);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取实时 PPG 指标。
 * @param[out] index 至少 3 个 double。[0] 心率（次/分），[1] 血氧饱和度（%），[2] 灌注指数。
 * @return 无返回值。
 * @note 初始化并连续输入有效帧后查询。结合电极状态与信号质量判断结果是否有效。
 */
SINGLE_HANDLE_API void SingleEeg_getRealTimeIndex(SingleEegHandle handle, double* index);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取八项脑波能量和脑状态指标。
 * @param[out] energyIndex 至少 8 个 double。依次为 Delta、Theta、低 Alpha、高 Alpha、低 Beta、高 Beta、低 Gamma、高 Gamma 的相对能量（%）。
 * @param[out] brainIndex 至少 4 个 double。[0] 专注度，[1] 放松度，[2] 保留，[3] 组合脑疲劳。
 * @return 无返回值。
 * @note 初始化并累计有效脑电后查询。NaN 表示当前指标无效。
 */
SINGLE_HANDLE_API void SingleEeg_getBrainIndex(SingleEegHandle handle, double* energyIndex, double* brainIndex);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 一次读取 HRV、有效 RR、频谱和 RR 直方图。
 * @param[in,out] out 调用方分配的 PPG_HRV_RESULT。调用前设 structSize = sizeof(PPG_HRV_RESULT)，字段定义见 PpgHrvResult.h。
 * @param[out] rr 清理后的 RR，单位 ms。最多最近 660 项，有效长度为 out->rrCount。
 * @param[in] rrCapacity rr 的 int 元素容量。
 * @param[out] frequency 频谱横坐标，单位 Hz，有效长度为 out->spectrumCount。
 * @param[out] power 与 frequency 一一对应的功率谱。
 * @param[in] spectrumCapacity frequency 和 power 各自的 double 元素容量。
 * @param[out] histogramX 直方图各桶起点，单位 ms，有效长度为 out->histogramCount。
 * @param[out] histogramY 与 histogramX 对应的 RR 计数。
 * @param[in] histogramCapacity 两个直方图数组各自的 int 元素容量，也是分桶数，范围 1～2000。
 * @return 1 成功，0 表示条件不足或参数无效。容量不足返回 -max(所需 RR 数, 所需频谱点数)，且不写入输出。
 * @note Init 后用 SetUserInfo 设置资料，再调用 setStart 并累积至少 4 个有效 RR。仅返回 1 时使用结果，按各 Count 遍历。各缓冲区由调用方持有，查询须与喂帧串行。
 * 
 * 频谱容量 16384 仅为示例。容量不足时按返回值扩容后再查询。
 */
SINGLE_HANDLE_API int SingleEeg_getPpgHrvResult(SingleEegHandle handle, PPG_HRV_RESULT* out, int* rr, int rrCapacity, double* frequency, double* power, int spectrumCapacity, int* histogramX, int* histogramY, int histogramCapacity);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 从质量最佳的 10 秒窗口提取一个真实代表心搏。
 * @param[out] ppg 代表周期的脉搏波数组。
 * @param[out] vpg 同一周期的一阶导波形数组。
 * @param[out] apg 同一周期的二阶导波形数组。
 * @param[in] capacity ppg、vpg、apg 每路可容纳的 double 元素数。
 * @param[out] fiducials 至少 14 个 int，依次为 on/sp/dn/dp/off/u/v/w/a/b/c/d/e/f 在周期内的下标，缺失为 -1。
 * @param[out] quality 可选的 float 指针，写入所选 10 秒窗口质量（0～100）。不需要时传 NULL。
 * @return 正值 N 为每路写入的点数，含起点 on=0 和终点 off=N-1。容量不足返回 -N，无有效周期或必需指针为空返回 0。
 */
SINGLE_HANDLE_API int SingleEeg_getBestPpgSingleBeat(SingleEegHandle handle, double* ppg, double* vpg, double* apg, int capacity, int* fiducials, float* quality);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取最佳代表心搏的 APG 附加指标。
 * @param[out] res 至少 14 个 double。[0～6] 七状态权重，[7] 分类（0～5），[8] 估算年龄（岁），[9] DPI，[10] SP，[11] BVT（保留正负号），[12] RBV，[13] K。
 * @return 1 成功，0 表示未初始化、空指针或指标无效。失败时非空 res 的 14 项清零。
 * @note 用 SetUserInfo 配置用户资料。和 getBestPpgSingleBeat 配合读取时，两次调用间停止喂帧和修改配置。
 */
SINGLE_HANDLE_API int SingleEeg_getBestPpgApgIndices(SingleEegHandle handle, double* res);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 查询最近 10 秒 PPG 信号质量。
 * @return 0～100 为有效评分。数据不足、脱落、无效或未初始化时返回 -1。
 */
SINGLE_HANDLE_API float SingleEeg_getPpgAnalysisQuality(SingleEegHandle handle);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 设置全程 PPG 输出滤波。
 * @param[in] bandpassEnabled 0 关闭带通，1 启用。
 * @param[in] lowHz 带通下限，单位 Hz，须大于 0。
 * @param[in] highHz 带通上限，单位 Hz，须大于 lowHz 且小于采样率的一半。
 * @param[in] order 带通原型阶数，1～8。
 * @param[in] stopbandDb 阻带衰减，1～100 dB。
 * @param[in] smoothingEnabled 0 关闭滑动平均，1 启用。
 * @param[in] windowMs 平滑窗口，1～2000 ms。
 * @return 1 成功，0 未初始化或参数无效，-1 高级接口关闭。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_setProcessedPpgFilter(SingleEegHandle handle, int bandpassEnabled, double lowHz, double highHz, int order, double stopbandDb, int smoothingEnabled, int windowMs);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取最佳窗口内逐搏形态指标的统计量。
 * @param[out] mean 均值，double 数组。
 * @param[out] median 中位数，double 数组。
 * @param[out] stddev 标准差，double 数组。
 * @param[out] p25 第 25 百分位，double 数组。
 * @param[out] p75 第 75 百分位，double 数组。
 * @param[out] iqr 四分位距，double 数组。
 * @param[out] skew 偏度，double 数组。
 * @param[out] kurtosis 峰度，double 数组。
 * @param[out] mad 平均绝对偏差，double 数组。
 * @param[in] capacity 上述九个数组各自的元素容量。
 * @param[out] quality 必须提供一个 float 元素，写入窗口质量（0～100）。
 * @return 正值为写入的指标数，容量不足返回负所需数，无结果或必需指针为空返回 0。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getBestPpgStatistics(SingleEegHandle handle, double* mean, double* median, double* stddev, double* p25, double* p75, double* iqr, double* skew, double* kurtosis, double* mad, int capacity, float* quality);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取一个最佳窗口统计指标的 UTF-8 名称。
 * @param[in] index 从 0 开始的指标下标。
 * @param[out] name 名称缓冲区，可传 NULL 查询所需长度。
 * @param[in] capacity name 的字节容量，包含字符串终止符。
 * @return 正值为写入字节数，含终止符。容量不足或 name 为 NULL 时返回负所需字节数，无结果或下标无效返回 0。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getBestPpgStatisticName(SingleEegHandle handle, int index, char* name, int capacity);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 查询共享 PPG 分析的采样率。
 * @return 采样率，单位 Hz。未初始化返回 0，高级接口关闭返回 -1。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getPpgAnalysisSampleRate(SingleEegHandle handle);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取本轮有效 RR 间期。
 * @param[out] rr int 数组，单位 ms。可传 NULL 查询所需容量。
 * @param[in] capacity rr 的 int 元素容量。
 * @return 正值为实际写入数。容量不足或 rr 为 NULL 时返回负所需数，无数据或未初始化返回 0，高级接口关闭返回 -1。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getPpgRR(SingleEegHandle handle, int* rr, int capacity);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取自 setStart 起的全程处理后 PPG。
 * @param[out] ppg double 数组，缺失样点保留 NaN。可传 NULL 查询所需容量。
 * @param[in] capacity ppg 的 double 元素容量。
 * @return 正值为实际写入点数。容量不足或 ppg 为 NULL 时返回负所需点数，无数据或未初始化返回 0。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getProcessedPpg(SingleEegHandle handle, double* ppg, int capacity);
/**
 * @param[in] handle SingleEeg_Create 返回的独立设备句柄。
 * @brief 读取全程处理后 PPG 的逐搏特征点。
 * @param[out] on 周期起点下标的 int 数组。
 * @param[out] sp 收缩峰下标的 int 数组。
 * @param[out] dn 重搏切迹下标的 int 数组。
 * @param[out] dp 重搏峰下标的 int 数组。
 * @param[out] off 周期终点下标的 int 数组。
 * @param[in] capacity 上述五个数组各自可容纳的心搏数。
 * @return 正值为写入的心搏数，容量不足返回负所需数，无结果或未初始化返回 0。
 * @note 私有函数（高级接口）。功能仅在 DLL 构建时 XYSHARE_PPG_INTERNAL_API=1 时启用。关闭时返回 -1，不写入输出。
 */
SINGLE_HANDLE_API int SingleEeg_getProcessedPpgFiducials(SingleEegHandle handle, int* on, int* sp, int* dn, int* dp, int* off, int capacity);
#ifdef __cplusplus
}
#endif