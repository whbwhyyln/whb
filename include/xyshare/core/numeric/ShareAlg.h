#pragma once
void updateWindow_Left(double* Signal, int Signal_len, double n);
void updateWindow_Right(double* Signal, int Signal_len, double n);
void updateWindow_avg(double* peakWindow, int peakWindow_len, double Y, unsigned char n);
double findMax(double* X,int X_Len);
double findMin(double* X,int X_Len);
//double power(double x, int n);
//double ln1px(double x);
//double mylog(double x);
//double factorial(int n);
//double sin_taylor(double x);
//double cos_taylor(double x);
//double my_tan(double x);
//double my_exp(double x);