#pragma once
#include <vector>

class OverlimitPro
{
public:
	OverlimitPro(int min, int max);
	~OverlimitPro();
	double Pro(double v);
private:
	int min;
	int max;

};

