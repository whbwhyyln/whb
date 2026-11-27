/*
* left move
*/
void updateWindow_Left(double* Signal, int Signal_len, double n) {
    for (int i = 0; i < Signal_len - 1; i++)
        Signal[i] = Signal[i + 1];
    Signal[Signal_len - 1] = n;
}

/*
* right move
*/
void updateWindow_Right(double* Signal, int Signal_len, double n)
{
    for (int i = Signal_len; i >= 1; i--)
    {
        Signal[i] = Signal[i - 1];
    }
    Signal[0] = n;
}
void updateWindow_avg(double* peakWindow, int peakWindow_len,double Y, unsigned char n)
{
    // Moving average buffer for LED data
    unsigned char i;
    for (i = peakWindow_len; i >= 1; i--)
    {
        peakWindow[i] = peakWindow[(unsigned char)(i - 1)];
    }
    peakWindow[0] = (Y / n);
}
double findMax(double* X,int X_Len)
{
    double res = X[0];
    int i;
    for (i = 1; i < X_Len; i++)
    {
        if (res < X[i])
            res = X[i];
    }
    return res;
}
double findMin(double* X,int X_Len)
{
    // Finds the minimum around the center of the buffer
    double res = X[0];
    unsigned char i;
    for (i = 1; i < X_Len; i++)
    {
        if (res > X[i])
            res = X[i];
    }
    return res;
}

//double power(double x, int n) {
//    double result = 1.0;
//    int i;
//    if (n > 0) {
//        for (i = 0; i < n; i++) {
//            result *= x;
//        }
//    }
//    else if (n < 0) {
//        for (i = 0; i > n; i--) {
//            result = result / x;
//        }
//    }
//    return result;
//}
//
//// 利用泰勒级数计算ln(1 + x) 
//double ln1px(double x) {
//    double sum = 0.0;
//    double term;
//    int n = 1;
//    do {
//        term = (n % 2 == 1 ? 1.0 : -1.0) * power(x, n) / n;
//        sum += term;
//        n++;
//    } while (term > 0.0000001 || term < -0.0000001);
//    return sum;
//}
//
//// 计算ln(x) 
//double mylog(double x) {
//    if (x <= 0) {
//        return 0;
//    }
//    int n = 0;
//    double a = x;
//    while (a > 2) {
//        a = a / 2;
//        n++;
//    }
//    if (a == 1) {
//        return n * 0.69314718056;  // ln(2)的近似值 
//    }
//    else {
//        a = a - 1;
//        return ln1px(a) + n * 0.69314718056;
//    }
//}
//
//// 计算阶乘 
//double factorial(int n) {
//    if (n == 0 || n == 1) {
//        return 1;
//    }
//    else {
//        return n * factorial(n - 1);
//    }
//}
//
//// 用泰勒级数计算正弦 
//double sin_taylor(double x) {
//    double result = 0;
//    //double term;
//    //int n = 0;
//    //int sign = 1;
//    //double x_rad = x;
//    //double vv;
//    //// 循环计算泰勒级数的每一项并累加 
//    //while (1) {
//    //    term = sign * power(x_rad, 2 * n + 1) / factorial(2 * n + 1);
//    //    if (term > 0)
//    //        vv = term;
//    //    else
//    //        vv = -1 * term;
//    //    if (vv < 0.000001) {  // 根据精度决定何时停止计算 
//    //        break;
//    //    }
//    //    result += term;
//    //    n++;
//    //    sign = -sign;
//    //}
//    return result;
//}
//
//double cos_taylor(double x) {
//    double result = 1.0;
//   /* double term = 1.0;
//    int n = 1;
//    double x_squared = x * x;
//    while (term > 0.000001 || term < -0.000001) {
//        term = -term * x_squared / ((2 * n - 1) * (2 * n));
//        result += term;
//        n++;
//    }*/
//    return result;
//}
//double my_tan(double x)
//{
//    return sin_taylor(x) / cos_taylor(x);
//}
//double my_exp(double x) {
//    double result = 1.0;
//    double term = 1.0;
//    int n = 1;
//    double error = 0.000001;
//    double vv;
//    if (term > 0)
//        vv = term;
//    else
//        vv = -1 * term;
//    while (vv > error) {
//        double numerator = 1.0;
//        double denominator = 1.0;
//        for (int i = 0; i < n; i++) {
//            numerator *= x;
//        }
//        for (int i = 1; i <= n; i++) {
//            denominator *= i;
//        }
//        term = numerator / denominator;
//        result += term;
//        n++;
//    }
//    return result;
//}