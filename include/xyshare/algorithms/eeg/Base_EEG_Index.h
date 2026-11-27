#pragma once
class Base_EEG_Index
{
public:
	double DeltaE;
	double ThetaE;
	double LowAlphaE;
	double HighAlphaE;
	double AlphaE;
	double LowBetaE; 
	double HighBetaE; 
	double BetaE;
	double LowGammaE;
	double HighGammaE;
	double GammaE;

	double Attension;
	double Relax;
	double Fatigure;
	double Ballance;
	double f[1024];
	double psd[1024];
	int fftLen;
};

