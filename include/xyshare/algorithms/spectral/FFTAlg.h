#pragma once
#include "xyshare/core/SignalDefinitions.h"
#include <complex>
#include <math.h>
struct Complex {
    double RealPart;
    double ImagePart;
};
//constexpr auto M_PI = 3.14159265358979;
#ifndef M_PI
#define M_PI 3.14159265358979323846

#define MAX(a,b) ((a)>(b)?(a):(b))
#define MIN(a,b) ((a)<(b)?(a):(b))
#define ABS(a) ((a)>0?(a):(-(a)))
#define DTWVERYBIG 100000000.0
#endif
void Add_Complex(Complex* src1, Complex* src2, Complex* dst);
void Sub_Complex(Complex* src1, Complex* src2, Complex* dst);
void Multy_Complex(Complex* src1, Complex* src2, Complex* dst);
void getWN( Complex* dst,double n, double size_n);
int FFT_remap(double* src, int size_n);
//
//
void FFT(double* src, double* f, double* dst, int size_n, int SampleRate);

void bit_reverse(std::vector<std::complex<double>>& x);
void FFT2(double* src, double* f, double* dst, int size_n, int SampleRate);
