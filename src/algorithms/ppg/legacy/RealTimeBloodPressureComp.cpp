#include "xyshare/algorithms/ppg/legacy/RealTimeBloodPressureComp.h"

RealTimeBloodPressureComp::RealTimeBloodPressureComp(int SampleRate)
{
    sBP_bias = 0; dBP_bias = 0;
    this->SampleRate = SampleRate;
    for (int i = 0; i < 7; i++)
    {
        SBP[i] = 120;
        DBP[i] = 80;
    }
    SBPNum = 0; DBPNum = 0;
    sBP = 120;
    dBP = 80;
}

RealTimeBloodPressureComp::~RealTimeBloodPressureComp()
{
}

void RealTimeBloodPressureComp::setUserInfo(int age, int sex)
{
    if (sex == 0)
    {
        if (age < 25) {
            sBP_bias = 0;
            dBP_bias = 0;
        }
        else if (age < 30) {
            sBP_bias = 0;
            dBP_bias = 2;
        }
        else if (age < 35) {
            sBP_bias = 2;
            dBP_bias = 3;
        }
        else if (age < 40) {
            sBP_bias = 5;
            dBP_bias = 7;
        }
        else if (age < 45) {
            sBP_bias = 9;
            dBP_bias = 8;
        }
        else if (age < 50) {
            sBP_bias = 13;
            dBP_bias = 9;
        }
        else if (age < 55) {
            sBP_bias = 19;
            dBP_bias = 11;
        }
        else if (age < 60) {
            sBP_bias = 22;
            dBP_bias = 11;
        }
        else if (age < 65) {
            sBP_bias = 31;
            dBP_bias = 13;
        }
        else if (age < 70) {
            sBP_bias = 35;
            dBP_bias = 15;
        }
        else if (age < 75) {
            sBP_bias = 38;
            dBP_bias = 18;
        }
        else {
            sBP_bias = 40;
            dBP_bias = 20;
        }

    }
    else {
        if (age < 20) {
            sBP_bias = -5;
            dBP_bias = -3;
        }if (age < 25) {
            sBP_bias = -5;
            dBP_bias = -1;
        }
        else if (age < 30) {
            sBP_bias = -3;
            dBP_bias = 0;
        }
        else if (age < 35) {
            sBP_bias = -1;
            dBP_bias = 1;
        }
        else if (age < 40) {
            sBP_bias = 1;
            dBP_bias = 4;
        }
        else if (age < 45) {
            sBP_bias = 7;
            dBP_bias = 5;
        }
        else if (age < 50) {
            sBP_bias = 13;
            dBP_bias = 6;
        }
        else if (age < 55) {
            sBP_bias = 19;
            dBP_bias = 7;
        }
        else if (age < 60) {
            sBP_bias = 24;
            dBP_bias = 9;
        }
        else if (age < 65) {
            sBP_bias = 30;
            dBP_bias = 10;
        }
        else if (age < 70) {
            sBP_bias = 35;
            dBP_bias = 15;
        }
        else if (age < 75) {
            sBP_bias = 38;
            dBP_bias = 18;
        }
        else {
            sBP_bias = 40;
            dBP_bias = 20;
        }
    }
}

void RealTimeBloodPressureComp::computeBP(int* peakPos, int* valleyPos,int len,unsigned char *bpIndex)
{
    int d1 = 0;//波谷到波峰的时间，上升沿
    int d2 = 0;//波峰到波谷的时间，下降沿
    int diff = peakPos[0] - valleyPos[0];//如果为正，说明波峰在后，波谷在前，如果为负反之
    bool b = diff > 0;
    for (int i = 0; i < len - 1; i++)
    {
        if (b) {
            //波峰在波谷的后面
            d1 += peakPos[i] - valleyPos[i];
            d2 += valleyPos[i + 1] - peakPos[i];
        }
        else {
            //波峰在波谷的前面
            d1 += peakPos[i + 1] - valleyPos[i];
            d2 += valleyPos[i] - peakPos[i];
        }
    }

    d1 = d1 / (len - 1);
    d2 = d2 / (len - 1);
    float sbp_temp = 235.0 - (float)d1 * 254.0 / SampleRate + sBP_bias;
    SBP[SBPNum++] = (unsigned char)sbp_temp;
    if (SBPNum >= 7)
        SBPNum = 0;
    sBP = chooseRate(SBP);


    float temp_dbp = 105.0 - ((float)d2 * 100.0 / SampleRate) + dBP_bias;
    DBP[DBPNum++] = temp_dbp;
    if (DBPNum >= 7)
        DBPNum = 0;
    dBP = chooseRate(DBP);
    bpIndex[0] = sBP;
    bpIndex[1] = dBP;

}
unsigned char RealTimeBloodPressureComp::chooseRate(unsigned char* rate)
{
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