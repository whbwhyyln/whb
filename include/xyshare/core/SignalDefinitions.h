#pragma once
#include<vector>
using namespace std;

#define DEVICETYPE 0 //0-血氧手环，1-脑电头带，2-wifi腕式手环，3-团体脑电头带，4-呼吸腰带，5-wifi心率带
#define EEGSAMPLERATE 250 //脑电血样设备-脑电采样率
//#define PhysiologicalSignalProcessLib_API __declspec(dllexport)
#define EEGANATIME 2048 //脑电分析时间长度大约为8秒钟
#define HRV_ANA_LEN 30*220 //最长大约5分钟RR间期数据去分析hrv和精神压力
#define HRVBRACLETAPPGTIME 800 //hrv血氧手环分析加速度指标时间8秒钟
#define DELETENUM 1;//删除rr标准差系数
#define NFFT 1024 //脑电求取能量fft点数


class ArrayMinMaxValIndex
{
public:
	int MinIndex, MaxIndex;
	double MinVal, MaxVal;
};

class BleOxOutData
{
public:
	vector<unsigned char> remainbyte;
	float* res;
	int resLen;
	int remainbyteLen;
};


enum class FilterType
{
	LowPass,//低通
	HighPass,//高通
	BandPass,//带通
	BandStop //带阻
};

enum class DeviceType
{
	USB_Device1,//道图用双通道脑电-脉搏波-皮电-皮温
	SingleBracket,//单指环
	DoubleBracket,//双指环
	EEGBrain,//脑电头带
	PolarECG //极地心电贴
};

//团体脑电指标分离包
class PackIndex
{
public:
	vector<unsigned char>eegPackIndex;
	vector<unsigned char>hrvPackIndex;
};
