#include "xyshare/core/numeric/OverlimitPro.h"
#include <random>
OverlimitPro::OverlimitPro(int min, int max)
{
	this->min = min;
	this->max = max;
}

OverlimitPro::~OverlimitPro()
{
}

double OverlimitPro::Pro(double v)
{
	double res = v;
	if (v < min)
		res = rand() % 5;
	if (v > max)
		res = max - 5 + rand() % 5;
	return res;
}
