#pragma once
// 跨平台 DLL 导出宏定义
#if defined(_WIN32) || defined(__WIN32__) || defined(WIN32)
	// Windows 平台
#ifndef DLL_EXPORT
#define DLL_EXPORT __declspec(dllexport)
#endif
#else
	// Linux/GCC/MinGW 平台
#ifndef DLL_EXPORT
#define DLL_EXPORT __attribute__((visibility("default")))
#endif
#endif

// 所有设备扩展PPG接口：仅内部测试/科研使用；普通对外SDK请关闭。
// 声明和导出始终保留。开关只控制高级功能是否执行，调用方使用同一份头文件。
// CMake构建可通过-DXYSHARE_PPG_INTERNAL_API=ON覆盖默认配置。
// VS 批生成直接读取本文件。对外发布时将下方默认值保留为 0。
#ifndef XYSHARE_PPG_INTERNAL_API
#ifdef XYSHARE_RESEARCH_PPG_INTERNAL_API
#define XYSHARE_PPG_INTERNAL_API XYSHARE_RESEARCH_PPG_INTERNAL_API
#else
#define XYSHARE_PPG_INTERNAL_API 0
#endif
#endif
#ifndef XYSHARE_RESEARCH_PPG_INTERNAL_API
#define XYSHARE_RESEARCH_PPG_INTERNAL_API XYSHARE_PPG_INTERNAL_API
#endif

// 三平台批生成共用下方设备 C API 开关。WindowsLib 是保留的历史总开关，三平台均保持 1。
// 选设备时修改各设备开关末尾的 0/1。AndroidLib 及后面的 Android 旧开关不控制本 CMake 构建。
#ifndef WindowsLib
#define WindowsLib 1
#endif
#ifndef AndroidLib
#define AndroidLib 0
#endif
// 三平台共用设备 C API
//1、脑电库
#ifndef SingleBrainPulseBleDeviceLib
#define SingleBrainPulseBleDeviceLib WindowsLib && 1 //单通道脑电头戴库
#endif
#ifndef VRDeviceLib
#define VRDeviceLib WindowsLib && 1 //VR库
#endif
#ifndef DualchannelEEGDeviceLib
#define DualchannelEEGDeviceLib WindowsLib && 1 // 双通道脑电头带库
#endif
#ifndef EEG4Lib
#define EEG4Lib WindowsLib && 1 //4导联脑电库
#endif
#ifndef EEG8Lib
#define EEG8Lib WindowsLib && 1 //8导联脑电库
#endif
#ifndef EEGHeadSetLib
#define EEGHeadSetLib WindowsLib && 0 //脑电头盔接口库
#endif
#ifndef EEGHolterDeviceLib
#define EEGHolterDeviceLib WindowsLib && 0 //脑电贴接口库
#endif

//2、血氧手环
#ifndef OxBracketDeviceResearchPro_Lib
#define OxBracketDeviceResearchPro_Lib WindowsLib && 1 //科研款手环库
#endif
#ifndef OxBracketDevice_Lib
#define OxBracketDevice_Lib WindowsLib && 1 //常规款手环库
#endif
#ifndef Bracket_RR_ProLib
#define Bracket_RR_ProLib WindowsLib && 0 //血氧手环rr模式库
#endif

//3、心电
#ifndef ECG_HolterDevice_APILib
#define ECG_HolterDevice_APILib WindowsLib && 1 //心电贴库 
#endif
#ifndef ECG_HolterDevoceLib
#define ECG_HolterDevoceLib WindowsLib && 0 //电贴-holter版本历史数据读取分析库
#endif
#ifndef PolarECG_Lib
#define PolarECG_Lib WindowsLib && 0 //极地心电贴库
#endif

//4、肌电
#ifndef EMG_HolterDeviceLib
#define EMG_HolterDeviceLib WindowsLib && 0 //肌电贴-holter版本历史数据读取分析
#endif

//5、呼吸
#ifndef RespProLib
#define RespProLib WindowsLib && 1 // 单导呼吸腰带库：验证程序已接入
#endif
#ifndef RespWaveProLib
#define RespWaveProLib WindowsLib && 0// 单纯处理呼吸信号库
#endif

//算法库
#ifndef OSEAECGLib
#define OSEAECGLib WindowsLib && 0 //直接读取int型心电数据离线分析hrv和精神压力
#endif
#ifndef PPGProLib
#define PPGProLib WindowsLib && 1 //直接分析脉搏波库，主要是波形特征提取
#endif
#ifndef HRVPro_Lib
#define HRVPro_Lib WindowsLib && 0 //hrv库
#endif
#ifndef IIRFilterLib
#define IIRFilterLib WindowsLib && 0 //iir滤波器库
#endif
#ifndef BloodPressureLib
#define BloodPressureLib WindowsLib && 0 // 血压算法库
#endif
#ifndef PPGSigQulityLib
#define PPGSigQulityLib WindowsLib && 0 //PPG signal quality assessment (NeuroKit2 templatematch+ICI)
#endif
#ifndef EcgRspSigQulityLib
#define EcgRspSigQulityLib WindowsLib && 0 //ECG/RSP signal quality assessment (templatematch + zhao2018 + Charlton2021)
#endif

// 其它设备
#ifndef MultilUSB_TwoInOneLib
#define MultilUSB_TwoInOneLib WindowsLib && 1 //原双通道（脑电，脉搏波，皮电，皮温）转为第二通道的皮电换成呼吸信号
#endif
#ifndef MultiUSBDongleLib
#define MultiUSBDongleLib WindowsLib && 1 //USBDongle库，连接心电贴、脑电头戴和血氧手环设备
#endif
#ifndef USBMulAIV8Lib
#define USBMulAIV8Lib WindowsLib && 1 //USBMULAIV8 板子 (动作波,测谎仪) AD5941
#endif

#ifndef AIEmotionLib
#define AIEmotionLib WindowsLib && 1 //usb血氧脉搏波设备 扁平
#endif

#ifndef USBPPG1Lib
#define USBPPG1Lib WindowsLib && 1 //usb血氧脉搏波设备
#endif

#ifndef ACGSRLib
#define ACGSRLib WindowsLib && 0 //高精度皮电-模拟电路版本
#endif
#ifndef RegistLib
#define RegistLib WindowsLib && 0 //注册用，注意发给客户的接口文件改为0
#endif
#ifndef LyingLib
#define LyingLib WindowsLib && 1 //说谎议-无分析版本
#endif

#ifndef LyingBPLib
#define LyingBPLib WindowsLib && 1 //血压说谎议-心率血氧版本
#endif
#ifndef LyingAnaLib
#define LyingAnaLib WindowsLib && 1 //说谎议-分析版本
#endif
#ifndef IMULib
#define IMULib WindowsLib && 0 //IMU测量设备接口库
#endif
#ifndef ChinaChipDeviceLib
#define ChinaChipDeviceLib WindowsLib && 1 //中国芯设备解码接口库
#endif
#ifndef USBMultiBioSignalLib
#define USBMultiBioSignalLib WindowsLib && 1 //usb多参数生理信号采集系统
#endif

//Android 库
// 1、脑电库
#ifndef EEGHolterDeviceAndroidLib
#define EEGHolterDeviceAndroidLib AndroidLib && 0 //脑电贴Android 接口
#endif
#ifndef SingleBrainPulseBleDevice_Android_Lib
#define SingleBrainPulseBleDevice_Android_Lib  AndroidLib && 1 //单通道脑电头戴Android库
#endif
#ifndef VRDeviceAndroidLib
#define VRDeviceAndroidLib AndroidLib && 1 //VR库
#endif
#ifndef DualchannelEEGDevice_AndroidLib
#define DualchannelEEGDevice_AndroidLib AndroidLib && 1 // 双通道脑电头带库
#endif
#ifndef EEG4DeviceAndroidLib
#define EEG4DeviceAndroidLib AndroidLib && 1 // 4通道脑电库
#endif
#ifndef EEG8DeviceAndroidLib
#define EEG8DeviceAndroidLib AndroidLib && 1 // 8通道脑电库
#endif
#ifndef EEGHeadSetDeviceAndroidLib
#define EEGHeadSetDeviceAndroidLib AndroidLib && 1 // 脑电头盔库
#endif

//2、血氧手环
#ifndef OxBracketDeviceResearchPro_AndroidLib
#define OxBracketDeviceResearchPro_AndroidLib AndroidLib && 1 //科研款手环库
#endif
#ifndef OxBracketDevice_AndroidLib
#define OxBracketDevice_AndroidLib AndroidLib && 1 //常规款手环库
#endif

//3、心电
#ifndef ECG_HolterDevice_Android_APILib
#define ECG_HolterDevice_Android_APILib AndroidLib && 1 //心电贴库
#endif

//4、肌电
#ifndef EMGHolterDeviceAndroidLib
#define EMGHolterDeviceAndroidLib AndroidLib && 1 //肌电贴Android 接口
#endif

//5、呼吸
#ifndef RespProAndroidLib
#define RespProAndroidLib AndroidLib && 1 // 呼吸腰带库
#endif

//6、说谎议
#ifndef LyingDeviceAndroidLib
#define LyingDeviceAndroidLib AndroidLib && 0 // 说谎议库
#endif
#ifndef AIEmotionAndroidLib
#define AIEmotionAndroidLib AndroidLib && 0 //AI情绪库
#endif

//7、usb多参数生理信号采集系统
#ifndef USBMultiBioSignalAndroidLib
#define USBMultiBioSignalAndroidLib AndroidLib && 0 //usb多参数生理信号采集系统
#endif
