#pragma once
class ProgressivePro
{
public:
	ProgressivePro(double startVal, int thr);
	~ProgressivePro();
	double getProValue(double c_V);
	void setMinMax(int min,int max);
private:
	int th;//渐进阈值
	double startIndexV;//初始指标值
	int min;
	int max;

};

