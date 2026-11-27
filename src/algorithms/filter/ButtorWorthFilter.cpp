#include "xyshare/algorithms/filter/ButtorWorthFilter.h"

//#include <stdexcept>


ButtorWorthFilter::ButtorWorthFilter(FilterType filterType)
{
    this->filterType = filterType;
}

ButtorWorthFilter::~ButtorWorthFilter()
{


}
void ButtorWorthFilter::initial(double low, double high, int SampleRate)
{
    switch (filterType)
    {
        case FilterType::LowPass:
            f_lp.setup(SampleRate, low);
            break;
        case FilterType::HighPass:
            f_hp.setup(SampleRate, low);
            break;
        case FilterType::BandPass:
            f_bp.setup(SampleRate, (low + high) / 2, high - low);
            break;
        case FilterType::BandStop:
            f_bs.setup(SampleRate, (low + high) / 2, high - low);
            break;
        default:
            break;
    }
}


double ButtorWorthFilter::filter(double rawSignal)
{
    double out = 0;
    switch (filterType)
    {
        case FilterType::LowPass:
            out = f_lp.filter(rawSignal);
            break;
        case FilterType::HighPass:
            out = f_hp.filter(rawSignal);
            break;
        case FilterType::BandPass:
            out = f_bp.filter(rawSignal);
            break;
        case FilterType::BandStop:
            out = f_bs.filter(rawSignal);
            break;
        default:
            break;
        }
    return out;
}
