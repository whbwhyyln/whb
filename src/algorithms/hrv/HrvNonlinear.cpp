#include "HrvComputeModules.h"
#include "xyshare/algorithms/hrv/HRVParamTable.h"
#include "xyshare/algorithms/spectral/FFTAlg.h"
#include "xyshare/core/numeric/VectorPro.h"
#include <algorithm>
#include <cmath>
#include <vector>

// HrvNonlinear: preserve the original arithmetic and iteration order for result parity.

void HrvNonlinear::ComputeNonLinearIndex(ComputeHRV& h)
{
    auto& rrInterval = h.rrInterval;
    auto& hrvIndex = h.hrvIndex;

    int Len = rrInterval.size();
    if (Len <= 1)
        return;

    double sumAbsDiff = 0.0;          // 相邻 RR 差的绝对值累计
    vector<double> vectorLengths;     // 相邻 RR 向量长度
    vector<double> sd1Projection;     // Poincaré 短轴投影
    vector<double> sd2Projection;     // Poincaré 长轴投影
    vectorLengths.reserve(Len - 1);
    sd1Projection.reserve(Len - 1);
    sd2Projection.reserve(Len - 1);

    for (int i = 0; i < Len - 1; ++i) {
        sumAbsDiff += std::abs(rrInterval[i + 1] - rrInterval[i]);
        vectorLengths.emplace_back(std::sqrt(rrInterval[i + 1] * rrInterval[i + 1] + rrInterval[i] * rrInterval[i]));
        sd1Projection.emplace_back(((double)rrInterval[i] - rrInterval[i + 1]) / std::sqrt(2));
        sd2Projection.emplace_back(((double)rrInterval[i] + rrInterval[i + 1]) / std::sqrt(2));
    }

    VectorPro vp;
    double VAI = sumAbsDiff / ((double)Len - 1);                             // 向量角度指数
    double VLI = vp.ListofSTD(vectorLengths);                                // 向量长度指数
    double SD1 = vp.max_List_Val(sd1Projection) - vp.min_List_Val(sd1Projection); // 短轴
    double SD2 = vp.max_List_Val(sd2Projection) - vp.min_List_Val(sd2Projection); // 长轴

    hrvIndex.non.SD1 = SD1;
    hrvIndex.non.SD2 = SD2;
    hrvIndex.non.VAI = VAI;
    hrvIndex.non.VLI = VLI;
}
