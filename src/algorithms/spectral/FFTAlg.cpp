#include "xyshare/algorithms/spectral/FFTAlg.h"
#include <vector>
#include "xyshare/core/numeric/ShareAlg.h"

//using namespace std;
// 位反转函数
void bit_reverse(std::vector<std::complex<double>>& x) {
    int n = x.size();
    for (int i = 1, j = 0; i < n; ++i) {
        for (int k = n >> 1; (j ^= k) < k; k >>= 1);
        if (i < j) std::swap(x[i], x[j]);
    }
}

// FFT函数
void FFT2(double* src, double* f, double* dst, int size_n, int SampleRate) {
    // 将输入数据转换为复数形式
    std::vector<std::complex<double>> x(size_n);
    for (int i = 0; i < size_n; ++i) {
        x[i] = std::complex<double>(src[i], 0.0);
    }

    // 位反转
    bit_reverse(x);

    // 迭代FFT
    for (int len = 2; len <= size_n; len <<= 1) {
        double theta = -2 * M_PI / len;
        std::complex<double> wlen(cos(theta), sin(theta));

        for (int i = 0; i < size_n; i += len) {
            std::complex<double> w(1);
            for (int j = 0; j < len / 2; ++j) {
                std::complex<double> u = x[i + j];
                std::complex<double> v = w * x[i + j + len / 2];
                x[i + j] = u + v;
                x[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }

    // 计算频率数组
    double df = static_cast<double>(SampleRate) / size_n;
    for (int i = 0; i < size_n; ++i) {
        f[i] = i * df;
    }

    // 计算输出幅值
    for (int i = 0; i < size_n; ++i) {
        //dst[i] = std::abs(x[i]);
        dst[i] = pow(std::abs(x[i]), 2) / size_n / (size_n / 2);
    }
}
void FFT(double* src, double* f, double* dst, int size_n, int SampleRate) {
    //size_n 要计算的fft点数 
    FFT_remap(src, size_n);
    int k = size_n;
    int z = 0;
    while (k /= 2) {
        z++;
    }
    k = z;
    Complex* src_com = (Complex*)malloc(sizeof(Complex) * size_n);
    for (int i = 0; i < size_n; i++) {
        src_com[i].RealPart = src[i];
        src_com[i].ImagePart = 0;
    }
    for (int i = 0; i < k; i++) {
        z = 0;
        for (int j = 0; j < size_n; j++) {
            if ((j / (1 << i)) % 2 == 1) {
                Complex wn;
                getWN(&wn,z, size_n);
                Multy_Complex(&src_com[j], &wn, &src_com[j]);
                z += 1 << (k - i - 1);
                Complex temp;
                int neighbour = j - (1 << (i));
                temp.RealPart = src_com[neighbour].RealPart;
                temp.ImagePart = src_com[neighbour].ImagePart;
                Add_Complex(&temp, &src_com[j], &src_com[neighbour]);
                Sub_Complex(&temp, &src_com[j], &src_com[j]);
            }
            else
                z = 0;
        }
    }
    for (int i = 0; i < size_n; i++) {
        f[i] = i * (double)SampleRate / (double)size_n;
        //dst[i] = 2*(power(src_com[i].ImagePart, 2) + power(src_com[i].RealPart, 2));
        dst[i] = (pow(src_com[i].ImagePart, 2) + pow(src_com[i].RealPart, 2)) / size_n / (size_n / 2);
    }

}
///////////////////////////////////////////////////////////////////
void Add_Complex(Complex* src1, Complex* src2, Complex* dst) {
    dst->ImagePart = src1->ImagePart + src2->ImagePart;
    dst->RealPart = src1->RealPart + src2->RealPart;
}
void Sub_Complex(Complex* src1, Complex* src2, Complex* dst) {
    dst->ImagePart = src1->ImagePart - src2->ImagePart;
    dst->RealPart = src1->RealPart - src2->RealPart;
}
void Multy_Complex(Complex* src1, Complex* src2, Complex* dst) {
    double r1 = 0.0, r2 = 0.0;
    double i1 = 0.0, i2 = 0.0;
    r1 = src1->RealPart;
    r2 = src2->RealPart;
    i1 = src1->ImagePart;
    i2 = src2->ImagePart;
    dst->ImagePart = r1 * i2 + r2 * i1;
    dst->RealPart = r1 * r2 - i1 * i2;
}
////////////////////////////////////////////////////////////////////
//在FFT中有一个WN的n次方项，在迭代中会不断用到
///////////////////////////////////////////////////////////////////
void getWN(Complex* dst,double n, double size_n) {
    double x = 2.0 * M_PI * n / size_n;
    //dst->ImagePart = -1*sin_taylor(x);
    //dst->RealPart = cos_taylor(x);
    dst->ImagePart = -1*std::sin(x);
    dst->RealPart = std::cos(x);
}
////////////////////////////////////////////////////////////////////
//定义FFT的初始化数据，因为FFT的数据经过重新映射，递归结构
///////////////////////////////////////////////////////////////////
int FFT_remap(double* src, int size_n) {

    if (size_n == 1)
        return 0;
    double* temp = (double*)malloc(sizeof(double) * size_n);
    for (int i = 0; i < size_n; i++)
        if (i % 2 == 0)
            temp[i / 2] = src[i];
        else
            temp[(size_n + i) / 2] = src[i];
    for (int i = 0; i < size_n; i++)
        src[i] = temp[i];
    free(temp);
    FFT_remap(src, size_n / 2);
    FFT_remap(src + size_n / 2, size_n / 2);
    return 1;
}