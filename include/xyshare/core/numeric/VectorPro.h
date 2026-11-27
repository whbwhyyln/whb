#pragma once
#include <vector>
#include "xyshare/core/SignalDefinitions.h"
using namespace std;
class VectorPro
{
public:
	VectorPro();
	~VectorPro();
	double max_List_Val(vector<double> listPPGData_Max);
	double min_List_Val(vector<double> listPPGData_Max);
	int min_List_Index(vector<double> listPPGData_Max);
	int min_List_Index(vector<float> listPPGData_Max);
	int max_List_Val(vector<int> listPPGData_Max);
	int max_List_Index(vector<double> listPPGData_Max);
	int max_List_Index(vector<float> listPPGData_Max);
	float max_List_Val(vector<float> listPPGData_Max);
	int min_List_Val(vector<int> listPPGData_Max);
	float min_List_Val(vector<float> listPPGData_Max);
	vector<double> List_Diff(vector<double> list);
	vector<int> List_Diff(vector<int> list);
	vector<double> SubList(vector<double> list, int IndexMin, int IndexMax);
	vector<double> SubVector(vector<double>l, int index, int len);
	vector<float> SubList(vector<float> list, int IndexMin, int IndexMax);
	vector<float> SubVector(vector<float>l, int index, int len);
	double mean(vector<int> list);
	double ListofSTD(vector<int> arr);
	float calculateMean(const std::vector<int>& arr);
	float calculateMean(const std::vector<float>& arr);
	float calculateStandardDeviation(const std::vector<int>& arr);
	float calculateStandardDeviation(const std::vector<float>& arr);
	double ListofSTD(vector<double> arr);
	double mean(vector<double> list);
	double mean(double* list, int len);
	vector<double>  list_sublist(vector<double> l1, vector<double> l2);
	vector<int> maxim_peaks_above_min_height(vector<double > pn_x, double n_min_height);
	double DotP(vector<double>l1, vector<double>l2);
	vector<double> ArrayReverse(vector<double> arr);
	vector<double> NumMulArray(double Num, vector<double>l);
	vector<double> ListAndList(vector<double>l1, vector<double>l2);
	vector<double> ListSub(vector<double>List, int startIndex, int ListLength);
	ArrayMinMaxValIndex ListMinMaxValIndex(vector<double>l);
	double ListSum(vector<double>l);
	double ListRMS(vector<int>l);
	double ListSTD(vector<int>l);
	int NumofGreatthanFiftyArr(vector<int>l);
	vector<int> ArrayofDiff(vector<int>l);
	int randr(int min, int max);
	//BleOxOutData BleOxDataTrans(vector<unsigned char>readComData, vector<unsigned char>remainComData);
	//bool DecodeData(vector<unsigned char> toDecodeData, int frameLen, float* res);

	vector<double> arr2vec(double* a, int a_size);
	vector<int> arr2vec(int* a, int a_size);
	int* vec2arr(vector<int> a);
	double* vec2arr(vector<double> a);
};

