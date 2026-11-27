#include "xyshare/core/numeric/VectorPro.h"
#include <math.h>
#include <numeric>


VectorPro::VectorPro()
{
}


VectorPro::~VectorPro()
{
}

double VectorPro::max_List_Val(vector<double> list)
{
	if (list.empty())  return 0;
	double maxVal = list[0]; // 假设第一个元素是最大值
	int len = list.size();
	for (size_t i = 1; i < len; ++i) // 从第二个元素开始遍历
	{
		if (list[i] > maxVal) // 如果当前元素大于最大值
		{
			maxVal = list[i]; // 更新最大值
		}
	}
	return maxVal; // 返回找到的最大值
}

double VectorPro::min_List_Val(vector<double> list)
{
	if (list.empty())  return 0; // 如果列表为空，返回0 
	int len = list.size();
	double minVal = list[0]; // 假设第一个元素是最小值 
	for (size_t i = 1; i < len; ++i) // 从第二个元素开始遍历 
	{
		if (list[i] < minVal) // 如果当前元素小于最小值 
		{
			minVal = list[i]; // 更新最小值 
		}
	}
	return minVal; // 返回找到的最小值 
}
int VectorPro::min_List_Index(vector<double> data)
{
	if (data.empty())  return -1; // 如果容器为空，返回-1表示无效索引 

	int minIndex = 0; // 假设第一个元素是最小值，记录其索引 
	double minVal = data[0]; // 假设第一个元素是最小值 
	int len = data.size();
	for (size_t i = 1; i < len; ++i) // 从第二个元素开始遍历 
	{
		if (data[i] < minVal) // 如果当前元素小于最小值 
		{
			minVal = data[i]; // 更新最小值 
			minIndex = static_cast<int>(i); // 更新最小值的索引 
		}
	}
	return minIndex; // 返回最小值的索引 
}

int VectorPro::min_List_Index(vector<float> listPPGData_Max)
{
	float temp = listPPGData_Max.at(0);
	int len = listPPGData_Max.size();
	int res = 0;
	for (int i = 0; i < len; i++) {
		if (listPPGData_Max.at(i) < temp) {
			temp = listPPGData_Max.at(i);
			res = i;
		}
	}
	return  res;

}
int VectorPro::max_List_Val(vector<int> listPPGData_Max)
{
	int temp = listPPGData_Max.at(0);
	int len = listPPGData_Max.size();
	for (int i = 0; i<len; i++) {
		if (listPPGData_Max.at(i)>temp) {
			temp = listPPGData_Max.at(i);
		}
	}
	return  temp;
}
int VectorPro::max_List_Index(vector<double> listPPGData_Max)
{
	double temp = listPPGData_Max.at(0);
	int len = listPPGData_Max.size();
	int res = 0;
	for (int i = 0; i<len; i++) {
		if (listPPGData_Max.at(i)>temp) {
			temp = listPPGData_Max.at(i);
			res = i;
		}
	}
	return  res;
}

int VectorPro::max_List_Index(vector<float> listPPGData_Max)
{
	float temp = listPPGData_Max.at(0);
	int len = listPPGData_Max.size();
	int res = 0;
	for (int i = 0; i < len; i++) {
		if (listPPGData_Max.at(i) > temp) {
			temp = listPPGData_Max.at(i);
			res = i;
		}
	}
	return  res;
}
float VectorPro::max_List_Val(vector<float> listPPGData_Max)
{
	float temp = listPPGData_Max.at(0);
	int len = listPPGData_Max.size();
	for (int i = 0; i<len; i++) {
		if (listPPGData_Max.at(i)>temp) {
			temp = listPPGData_Max.at(i);
		}
	}
	return  temp;
}
int VectorPro::min_List_Val(vector<int> listPPGData_Max)
{
	int temp = listPPGData_Max.at(0);
	int len = listPPGData_Max.size();
	for (int i = 0; i<len; i++) {
		if (listPPGData_Max.at(i)<temp) {
			temp = listPPGData_Max.at(i);
		}
	}
	return  temp;
}
float VectorPro::min_List_Val(vector<float> listPPGData_Max)
{
	float temp =listPPGData_Max.at(0);
	int len = listPPGData_Max.size();
	for (int i = 0; i<len; i++) {
		if (listPPGData_Max.at(i)<temp) {
			temp = listPPGData_Max.at(i);
		}
	}
	return  temp;
}
vector<double> VectorPro::List_Diff(vector<double> list)
{
	int list_len = list.size();
	vector<double> res;
	if (list_len>1) {
		for (int i = 0; i<list_len - 1; i++) {
			res.push_back(list.at(i + 1) - list.at(i));
		}
	}
	else {
		res = list;
	}
	return  res;
}
vector<int> VectorPro::List_Diff(vector<int> list)
{
	int list_len = list.size();
	vector<int> res;
	if (list_len>1) {
		for (int i = 0; i<list_len - 1; i++) {
			res.push_back(list.at(i + 1) - list.at(i));
		}
	}
	else {
		res = list;
	}
	return  res;
}
vector<double> VectorPro::SubList(vector<double> list, int IndexMin, int IndexMax)
{
	vector<double> subList;
	for (int i = IndexMin; i< fmin(IndexMax, list.size()); i++)
	{
		subList.push_back(list.at(i));
	}
	return subList;
}
vector<double> VectorPro::SubVector(vector<double>l, int index, int len)
{
	vector<double>temp;
	int len1 = l.size() - index;
	if (len > len1) {
		len = len1;
	}
	for (int i = index; i < index + len; i++)
	{
		temp.push_back(l.at(i));
	}
	return temp;
}

vector<float> VectorPro::SubList(vector<float> list, int IndexMin, int IndexMax)
{
	vector<float> subList;
	for (int i = IndexMin; i < fmin(IndexMax, list.size()); i++)
	{
		subList.push_back(list.at(i));
	}
	return subList;
}
vector<float> VectorPro::SubVector(vector<float>l, int index, int len)
{
	vector<float>temp;
	int len1 = l.size() - index;
	if (len > len1) {
		len = len1;
	}
	for (int i = index; i < index + len; i++)
	{
		temp.push_back(l.at(i));
	}
	return temp;
}
double VectorPro::mean(vector<int> list)
{
	double sum = 0;
	for (int i = 0; i<list.size(); i++)
	{
		sum = sum + list.at(i);
	}
	return sum / list.size();
}
double VectorPro::ListofSTD(vector<int> arr)
{
	double temp = 0;
	double meantemp = mean(arr);
	for (int i = 0; i<arr.size(); i++)
	{
		temp = (double)(temp + pow(arr.at(i) - meantemp, 2));
	}

	return (double)sqrt(temp / (arr.size() - 1));
}

// 计算数组的平均值
float VectorPro::calculateMean(const std::vector<int>& arr) {
	float sum = 0;
	for (const auto& num : arr) {
		sum += num;
	}
	return sum / arr.size();
}
float VectorPro::calculateMean(const std::vector<float>& arr) {
	float sum = 0;
	for (const auto& num : arr) {
		sum += num;
	}
	return sum / arr.size();
}

// 计算数组的标准差
float VectorPro::calculateStandardDeviation(const std::vector<int>& arr) {
	float mean = calculateMean(arr);
	float variance = 0;
	for (const auto& num : arr) {
		variance += pow(num - mean, 2);
	}
	variance /= arr.size();
	return sqrt(variance);
}
float VectorPro::calculateStandardDeviation(const std::vector<float>& arr) {
	float mean = calculateMean(arr);
	float variance = 0;
	for (const auto& num : arr) {
		variance += pow(num - mean, 2);
	}
	variance /= arr.size();
	return sqrt(variance);
}
double VectorPro::ListofSTD(vector<double> arr)
{
	double temp = 0;
	double meantemp = mean(arr);
	for (int i = 0; i<arr.size(); i++)
	{
		temp = (double)(temp + pow(arr.at(i) - meantemp, 2));
	}

	return (double)sqrt(temp / (arr.size() - 1));
}
double VectorPro::mean(vector<double> list)
{
	if (list.empty()) return 0;
	double meanres = std::accumulate(list.begin(), list.end(), 0.0) / list.size();
	return meanres;
}
double VectorPro::mean(double* list,int len)
{
	double sum = 0;
	for (int i = 0; i< len; i++)
	{
		sum = sum + list[i];
	}
	return sum / len;
}
vector<double>  VectorPro::list_sublist(vector<double> l1, vector<double> l2)
{
	vector<double> res;
	for (int i = 0; i<l1.size(); i++) {
		res.push_back(l1.at(i) - l2.at(i));
	}
	return res;
}
vector<int> VectorPro::maxim_peaks_above_min_height(vector<double > pn_x, double n_min_height)
{
	vector<int> pn_locs;
	int n_size = pn_x.size();
	int i = 1;
	int n_width = 0;
	int pn_npks = 0;
	while (i < n_size - 1) {
		if (pn_x.at(i) > n_min_height && pn_x.at(i) > pn_x.at(i - 1)) {
			n_width = 1;
			while (i + n_width < n_size && pn_x.at(i) == pn_x.at(i + n_width))
				n_width++;
			if (pn_x.at(i) > pn_x.at(i + n_width) && (pn_npks) < 15) {
				pn_locs.push_back(i);
				pn_npks++;
				i += n_width + 1;
			}
			else {
				i += n_width;
			}
		}
		else {
			i++;
		}
	}
	return pn_locs;
}

/******************************************************************************
**����:����LIst�ĵ��
**�������:
**�������:
**����:
**����:
**�ο�:
*******************************************************************************/
double VectorPro::DotP(vector<double>l1, vector<double>l2)
{
	double D = 0;
	int len1 = l1.size(); 
	int len2 = l2.size(); 
	int len=fmin(len1, len2);

	for (int i = 0; i<len; i++)
	{
		D += l1.at(i)*l2.at(i);
	}
	return D;
}

/******************************************************************************
**����:��תһά����
**�������:
**�������:
**����:whb
**����:
**�ο�:
*******************************************************************************/
vector<double> VectorPro::ArrayReverse(vector<double> arr)
{
	vector<double>out;
	int len = arr.size();
	for (int i = 0; i<len; i++)
	{
		out.push_back(arr.at(len - i - 1));
	}
	return out;
}

/******************************************************************************
**����:��������ĳ˻�
**�������:
**�������:
**����:
**����:
**�ο�:
*******************************************************************************/

vector<double> VectorPro::NumMulArray(double Num, vector<double>l)
{
	vector<double>res;
	for (int i = 0; i<l.size(); i++)
	{
		res.push_back(Num*l.at(i));
	}
	return res;
}

vector<double> VectorPro::ListAndList(vector<double>l1, vector<double>l2)
{
	vector<double>res;
	int len = fmin(l1.size(), l2.size());
	for (int i = 0; i<len; i++)
	{
		res.push_back(l1.at(i) + l2.at(i));
	}
	return res;
}
/******************************************************************************
**����:double�������Ӽ�
**�������:double������,��ʼ���������鳤��
**�������:double�������Ӽ�
**����:
**����:
**�ο�:
*******************************************************************************/
vector<double> VectorPro::ListSub(vector<double>List, int startIndex, int ListLength)
{
	vector <double>l;
	for (int i = 0; i<fmin(ListLength, List.size() - startIndex); i++)
	{
		l.push_back(List.at(i + startIndex));
	}
	return l;
}

/******************************************************************************
**����:��ȡһά��������ֵ�����ֵ��������Сֵ����Сֵ����
**�������:
**�������:
**����:
**����:
**�ο�:
*******************************************************************************/
ArrayMinMaxValIndex VectorPro::ListMinMaxValIndex(vector<double>l)
{
	int MaxPosition = 0;
	int MinPosition = 0;
	double Max = l.at(0);
	double Min = Max;
	for (int i = 1; i<l.size(); i++)
	{
		if (Max<l.at(i))
		{
			Max = l.at(i);
			MaxPosition = i;
		}
		if (Min>l.at(i))
		{
			Min = l.at(i);
			MinPosition = i;
		}
	}
	ArrayMinMaxValIndex AM;
	AM.MaxVal = Max;
	AM.MaxIndex = MaxPosition;
	AM.MinVal = Min;
	AM.MinIndex = MinPosition;
	return AM;
}

/******************************************************************************
**����:�������
**�������:
**�������:
**����:
**����:
**�ο�:
*******************************************************************************/
double VectorPro::ListSum(vector<double>l)
{
	double sum=0;
	for (int i = 0; i<l.size(); i++)
	{
		sum += l.at(i);
	}
	return sum;
}
/******************************************************************************
**����:
**�������:
**�������:
**����:
**����:
**�ο�:
*******************************************************************************/
double VectorPro::ListRMS(vector<int >l)
{
	double temp = 0;
	if (l.size() == 0) return 0;
	else
	{
		for (int i = 0; i<l.size(); i++)
		{
			temp = temp + pow(l.at(i), 2);
		}
		return sqrt(temp / l.size());
	}
}

/******************************************************************************
**����:RR���ڱ�׼��
**�������:
**�������:
**����:
**����:
**�ο�:
*******************************************************************************/
double VectorPro::ListSTD(vector<int>l)
{
	double temp = 0;
	if (l.size() == 0) return 0;
	else
	{
		for (int i = 0; i<l.size(); i++)
		{
			temp += pow(l.at(i) - mean(l), 2);
		}
		return sqrt(temp / (l.size() - 1));
	}
}
/******************************************************************************
**����:
**�������:
**�������:
**����:
**����:
**�ο�:
*******************************************************************************/
int VectorPro::NumofGreatthanFiftyArr(vector<int>l)
{
	int Num = 0;
	for (int i = 0; i<l.size(); i++)
	{
		if (abs(l.at(i))>50)
		{
			Num++;
		}
	}
	return Num;
}
/******************************************************************************
**����:
**�������:
**�������:
**����:
**����:
**�ο�:
*******************************************************************************/
vector<int> VectorPro::ArrayofDiff(vector<int>l)
{
	vector<int> res;
	if (l.size()<2)
	{
		res.push_back(1);
		return res;
	}

	else
	{
		for (int i = 0; i<l.size() - 1; i++)
		{
			res.push_back(l.at(i + 1) - l.at(i));
		}
	}
	return res;
}

int VectorPro::randr(int min, int max)
{
	int ran_num;
	ran_num = rand() % (max - min + 1) + min;
	return ran_num;
}
//bool VectorPro::DecodeData(vector<unsigned char> toDecodeData,int frameLen, float* res) {
//	int k = 0;
//	int len = toDecodeData.size();
//	bool flag = false;
//	for (int i = 0; i < len / frameLen; i++) {
//		if (toDecodeData.at(i * 14) == 0xFF && toDecodeData.at(i * 14+1) == 0x11 && toDecodeData.at(i * 14 + 2) == 0x02) {
//			int v0 = (toDecodeData.at(i * 14 + 5) & 0xff) << 16;
//			int v1 = (toDecodeData.at(i * 14 + 6) & 0xff) << 8;
//			int v2 = (toDecodeData.at(i * 14 + 11) & 0xff);
//			float ir = (-1 * ((float)v0 + (float)v1 + (float)v2)) / pow(2, 21) * 1.2;
//			v0 = (toDecodeData.at(i * 14 + 8) & 0xff) << 16;
//			v1 = (toDecodeData.at(i * 14 + 9) & 0xff) << 8;
//			v2 = (toDecodeData.at(i * 14 + 12) & 0xff);
//			double red = (-1 * ((float)v0 + (float)v1 + (float)v2)) / pow(2, 21) * 1.2;
//			v0 = (toDecodeData.at(i * 14 + 4) & 0xff) << 8;
//			v1 = toDecodeData.at(i * 14 + 7) & 0xff;
//			float ba = ((float)v0 + (float)v1) / 4096.0 * 3.3;
//			ba = (ba - 1.96) / 0.56 * 100;
//			res[k++] = ir;
//			res[k++] = red;
//			res[k++] = ba;
//		}
//		flag = true;
//	}
//	return flag;
//}
//BleOxOutData VectorPro::BleOxDataTrans(vector<unsigned char>readComData,vector<unsigned char>remainComData) {
//	BleOxOutData bleOxOutData;
//	int read_Len = readComData.size();
//	for (int i = 0; i < read_Len; i++)
//		remainComData.push_back(readComData.at(i));
//	unsigned char ff = 0xFF;
//	unsigned char d1 = 0x11;
//	unsigned char d2 = 0x02;
//	int framelength = 14;
//	//��ȡ����һ��֡ͷλ��
//	int allLen = remainComData.size();
//	int index = -1;
//	for (int i = 0; i < allLen - 2; i++) {
//		if (remainComData.at(i) == ff && remainComData.at(i + 1) == d1 && remainComData.at(i + 2) == d2) {
//			index = i;
//			break;
//		}
//	}
//	int totallength = allLen - index;
//	if (index != -1 && totallength >= framelength) {
//		int sublength = totallength / framelength * framelength; //��ȡframelength�ı���
//		vector<unsigned char>  toDecodeData;
//		for (int i = 0; i < sublength; i++) {
//			toDecodeData.push_back(remainComData.at(index + i));
//
//		}
//		float* validdata = new float[sublength / framelength * 3];
//
//		bool flag = DecodeData(toDecodeData, framelength, validdata);
//		if (flag) {
//			int length = sublength / framelength;
//			for (int i = 0; i < length; i++) {
//				float ir = validdata[i * 3]; //���
//				float red = validdata[i * 3 + 1]; //����
//				float tempdata_battery = validdata[i * 3 + 2]; //����
//			}
//		}
//		
//		
//		//ȥ����������֡���������������ݣ����´βɼ������ݽ����ۻ�����
//		vector<unsigned char>remainbyte;
//		for (int i = sublength + index; i < allLen; i++)
//			remainbyte.push_back(remainbyte.at(i));
//		for (int i = 0; i < sublength + index; i++)
//			remainComData.erase(remainComData.begin());
//		
//		
//		bleOxOutData.res = validdata;
//		bleOxOutData.remainbyteLen = allLen - (sublength + index);
//		bleOxOutData.remainbyte = remainbyte;
//		bleOxOutData.resLen = sublength / framelength * 3;
//	}
//	else {
//		bleOxOutData.res = NULL;
//		bleOxOutData.remainbyteLen = allLen;
//		bleOxOutData.remainbyte = readComData;
//		bleOxOutData.resLen = 0;
//	}
//	return bleOxOutData;
//}

vector<double> VectorPro::arr2vec(double* a, int a_size)
{
	vector<double> res;
	for (int i = 0; i < a_size; i++)
	{
		res.push_back(a[i]);
	}
	return res;
}

vector<int> VectorPro::arr2vec(int* a, int a_size)
{
	vector<int> res;
	for (int i = 0; i < a_size; i++)
	{
		res.push_back(a[i]);
	}
	return res;
}
int* VectorPro::vec2arr(vector<int> a)
{
	int l = a.size();
	int* res = new int[l];
	for (int i = 0; i < l; i++)
	{
		res[i] = a.at(i);
	}
	return res;
}
double* VectorPro::vec2arr(vector<double> a)
{
	int  l = a.size();
	double* res = new double[l];
	for (int i = 0; i < l; i++)
	{
		res[i] = a.at(i);
	}
	return res;
}