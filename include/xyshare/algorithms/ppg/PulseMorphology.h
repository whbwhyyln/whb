#pragma once

// ppgalg.cpp 与原有 PpgPwa.cpp 是同一套 pyPPG 实现。统一使用一份类型声明，
// 避免调用方同时包含两个头文件时重复定义 ppg::PpgSignals 等结构体。
#include "xyshare/algorithms/ppg/compatibility/PpgPwa.h"

namespace ppg {
// 全程输出专用预处理；两个滤波开关独立，不改变旧流水线的默认行为。
PpgSignals preprocess_configured(const std::vector<double>& v, double fs,
    bool bandpass, double lowHz, double highHz, int order, double stopbandDb,
    bool smoothing, int windowMs);
}
