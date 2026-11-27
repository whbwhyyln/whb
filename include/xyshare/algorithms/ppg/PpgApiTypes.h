#pragma once
#ifndef __cplusplus
#include <stdbool.h>
#endif
/* PPG 公共数据类型与 C 符号导出约定（Windows/Android/Linux）。
 * 原始PPG须由设备解码层统一极性（收缩峰向上），不得输入显示滤波后的波形。
 * 正式采集start清除旧窗口；默认每1秒评估最近10秒质量，每5秒提取特征。
 * 查询不触发重新选窗：单周期、统计及APG附加指标使用相同最佳10秒缓存。
 * 正返回值为写入数量或成功标志1，具体以各接口说明为准；容量不足返回-所需数量且不写输出；无结果/无初始化返回0。
 * 不同查询间不要同时输入数据；设备实例及查询非线程安全。
 */
#if defined(_WIN32)
#define PPG_ANALYSIS_API __declspec(dllexport)
#else
#define PPG_ANALYSIS_API __attribute__((visibility("default")))
#endif
#ifdef __cplusplus
#define PPG_EXTERN extern "C"
#else
#define PPG_EXTERN extern
#endif

#include "PpgHrvResult.h"

