#include "xyshare/core/numeric/ProgressivePro.h"
#include <vector>
#include <random>

/*
* 功能：指标渐进处理，防止实时指标前后波动较大
* 
*/
ProgressivePro::ProgressivePro(double startVal,int thr)
{
	this->th = thr;
	this->startIndexV = startVal;
    min = 0;//默认最小是0，如果需要改变最小值通过setMinMax函数改变其值
    max = 100;//默认最大值是100，如果需要改变最小值通过setMinMax函数改变其值
}

ProgressivePro::~ProgressivePro()
{

}
/*
* 设置最大和最小限制
*/
void ProgressivePro::setMinMax(int min, int max)
{
    this->min = min;
    this->max = max;
}
double ProgressivePro::getProValue(double c_V)
{
    if (c_V - startIndexV > th)
        c_V = startIndexV + rand() % th;
    else if (c_V - startIndexV < -1* th)
        c_V = startIndexV - (rand() % th);
    c_V = c_V <= min ? rand() % th : c_V;
    c_V = c_V >= max ?(max-th/2.0)+ (rand() % th) : c_V;
    startIndexV = c_V;
    return c_V;
}
