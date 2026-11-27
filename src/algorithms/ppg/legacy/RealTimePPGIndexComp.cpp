#include "xyshare/algorithms/ppg/legacy/RealTimePPGIndexComp.h"
#include <algorithm>

RealTimePPGIndexComp::RealTimePPGIndexComp(int SampleRate, DeviceType DeviceType)
{
	this->SampleRate = SampleRate;
	this->deviceType = DeviceType;
	hr = 60; spox = 97; perfusion = 1;
    for (int i = 12; i >= 1; i--)
    {
        HR[(unsigned char)(i - 1)] = 70;
        SpO2[(unsigned char)(i - 1)] = 98;
    }
    for (int i = 0; i < 3; i++)
        pi[i] = 1;

    temp_hr = 0;
    temp_spo2 = 0;

}

RealTimePPGIndexComp::~RealTimePPGIndexComp()
{
}

float RealTimePPGIndexComp::startSpoxCompute(float DC_IR, float DC_RED, float AC_IR, float AC_RED)
{
    float ac_div, dc_div;
    float xv;
    float ox = 0;
    int i;

    if (AC_RED == 0)
        return -1;
    if (DC_IR == 0)
        return -1;

    ac_div = AC_IR / AC_RED;

    dc_div = DC_RED / DC_IR;
    xv = ac_div * dc_div;
    if (deviceType == DeviceType::USB_Device1) {

        if (xv > 2.5)
            xv = 2.5;
        if (xv > 1.65)
            ox = xv + 97.45-1;// 暂时减去1
        else
            ox = -2.1891 * xv * xv + 10.031 * xv + 88.277;
    }
    if (deviceType == DeviceType::DoubleBracket || deviceType == DeviceType::SingleBracket)
    {
        //双指套和单指套
        /*if (xv < 1.59094)
            ox = -42.09 * xv * xv + 132.59 * xv - 10.391;
        else
            ox = 10.383 * xv + 78.658;*/
        if (xv < 1.44817)
            ox = 38.795 * xv + 43.184;
        else
            ox = 9.9711 * xv + 82.791;

    }
    if (deviceType == DeviceType::PolarECG)
    {
        //(110.3 - 32.8 * (red_AC / red_DC / (tmp / ir_DC)));
        xv = AC_RED / DC_RED / (AC_IR / DC_IR);
        ox = -32.8 * xv + 110.3;
    }
    if (deviceType == DeviceType::EEGBrain)
    {
        xv = ac_div * dc_div;
        if (xv > 2.5)
            xv = 2.5;
        if (xv > 1.65)
            ox = xv + 97.45;
        else
            ox = -2.1891 * xv * xv + 10.031 * xv + 88.277 + 1.3;
    }
    if (ox > 100)
        ox = 99.8;
    float lastSpox = SpO2[0];
    if ((ox > 70) && (ox < 100))
    {
        for (i = 11; i >= 1; i--)
        {
            SpO2[i] = SpO2[(unsigned char)(i - 1)];
        }
        if (ox - lastSpox > 0.8)
            ox = lastSpox + 0.8;
        if (ox - lastSpox < -0.4)
            ox = lastSpox - 0.4;
        SpO2[0] = ox;
    }
    double tempOx[12];
    for (int i = 0; i < 12; i++)
    {
        tempOx[i] = SpO2[i];
    }

    std::sort(tempOx, tempOx + 12);
    double sum = 0;
    for (int i = 3; i < 9; i++)
        sum += tempOx[i];
    spox= sum / 6;
    return spox;
}

float RealTimePPGIndexComp::startHrCompute(int* IR_Peaks,int peak_size)
{
    unsigned char i;
    if (peak_size < 1)
    {
        return 0;
    }
    for (int i = 0; i < peak_size - 1; i++)
    {
        int rr = IR_Peaks[i + 1] - IR_Peaks[i];
        float hr = 60 * SampleRate / rr;
        if ((hr > 40) && (hr < 220))
        {
            for (int j = 11; j >= 1; j--)
            {
                HR[j] = HR[(unsigned char)(j - 1)];
            }
            HR[0] = hr;
        }
    }
    
    return chooseRate(HR);
    
}

float RealTimePPGIndexComp::startPerfusionComp(float DC_IR, float AC_IR)
{
    double temppi = AC_IR * 1.70 / DC_IR * 1000;
    temppi = temppi < 0 ? -1 * temppi : temppi;
    //temppi = temppi > 20 ? 20 : temppi;
    return temppi;
}
float RealTimePPGIndexComp::calculate_spo2(float* ir_data, float* red_data, int n) {
    double ac_ir = 0.0;
    double ac_red = 0.0;
    double dc_ir = 0.0;
    double dc_red = 0.0;

    // 计算AC和DC分量
    for (int i = 0; i < n; i++) {
        ac_ir += ir_data[i] - (ir_data[i] + red_data[i]) / 2;
        ac_red += red_data[i] - (ir_data[i] + red_data[i]) / 2;
        dc_ir += (ir_data[i] + red_data[i]) / 2;
        dc_red += (ir_data[i] + red_data[i]) / 2;
    }

    ac_ir /= n;
    ac_red /= n;
    dc_ir /= n;
    dc_red /= n;

    // 计算R值
    double r = (ac_red / dc_red) / (ac_ir / dc_ir);

    // 计算血氧饱和度
    return  r;
}

unsigned char RealTimePPGIndexComp::chooseRate(unsigned char* rate)
{
    // Returns the average rate, after removing the lowest and highest values (based on the number of found HR removing 2-4-6 values).
    unsigned char max, min, i, nb;
    unsigned int sum, fullsum;
    max = rate[0];
    min = rate[0];
    sum = 0;
    nb = 0;
    fullsum = 0;
    for (i = 7; i >= 1; i--)
    {
        if (rate[(unsigned int)(i - 1)] > 0)
        {
            if (rate[(unsigned int)(i - 1)] > max)
            {
                max = rate[(unsigned int)(i - 1)];
            }
            if (rate[(unsigned int)(i - 1)] < min)
            {
                min = rate[(unsigned int)(i - 1)];
            }
            sum += rate[(unsigned int)(i - 1)];
            nb++;
        }
    }

    if (nb > 2)
        fullsum = (sum - max - min) * 10 / (nb - 2);
    else if (nb > 0)
        fullsum = (sum) * 10 / (nb);

    sum = fullsum / 10;

    if (fullsum - sum * 10 > 4)
        sum++;
    return sum;
}

