#include "xyshare/algorithms/ppg/legacy/RealTimeAPPGGenerate.h"

RealTimeAPPGGenerate::RealTimeAPPGGenerate(int SampleRate)
{
	this->sampleRate = SampleRate;
}

RealTimeAPPGGenerate::~RealTimeAPPGGenerate()
{
}


void RealTimeAPPGGenerate::initial_ppg_diff_lp(double cutoff)
{
    lp_diff.setup(sampleRate, cutoff);
    

}
void RealTimeAPPGGenerate::initial_appg_diff_lp(double cutoff)
{
    lp_a_diff.setup(sampleRate, cutoff);
}


/*
* 针对脉搏波求取加速度脉搏波
*/

float RealTimeAPPGGenerate::getAPPG(float raw_ppg)
{
    filter_diff = lp_diff.filter(raw_ppg - lastdata1);
    lastdata1 = raw_ppg;
    double output = lp_a_diff.filter(filter_diff - lastdata2);
    lastdata2 = filter_diff;
    return output;
}

