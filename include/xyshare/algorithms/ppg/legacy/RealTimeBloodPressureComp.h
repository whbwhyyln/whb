#pragma once
class RealTimeBloodPressureComp
{
public:
	RealTimeBloodPressureComp(int SampleRate);
	~RealTimeBloodPressureComp();
	void setUserInfo(int age, int sex);//男性为1，女性为0

	void computeBP(int* peakPos, int* valleyPos, int len, unsigned char* bpIndex);
	unsigned char chooseRate(unsigned char* rate);
	//根据脉搏波的波峰和波谷位置计算实时血压
private:
	int sBP_bias, dBP_bias;//真实的收缩压和舒张压偏执量 与年龄性别的对照关系
	int SampleRate;//信号采样率
	unsigned char SBP[7];//收缩压
	unsigned char DBP[7];//舒张压
	int SBPNum, DBPNum;
	unsigned sBP, dBP;
};

