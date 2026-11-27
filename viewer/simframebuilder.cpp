#include "simframebuilder.h"

#include <cmath>

namespace {
constexpr double kPi = 3.14159265358979323846;

struct EegSim {
    quint32 state = 123456789u;
    int sampleIndex = 0;

    double noise()
    {
        state = state * 1664525u + 1013904223u;
        const double u = static_cast<double>(state >> 8) / 16777216.0;
        return u * 2.0 - 1.0;
    }

    double next()
    {
        const double t = sampleIndex / 250.0;
        double v = 11.0 * std::sin(2.0 * kPi * 10.0 * t)
                 + 5.5 * std::sin(2.0 * kPi * 5.5 * t + 0.7)
                 + 2.2 * std::sin(2.0 * kPi * 18.0 * t + 1.3)
                 + 1.8 * noise();

        const double phase = std::fmod(t, 4.0);
        if (phase < 0.24)
            v += 28.0 * std::sin(kPi * phase / 0.24);

        ++sampleIndex;
        return v;
    }
};
}

void SimFrameBuilder::encodeEegUv(double uv, unsigned char *out)
{
    int signedValue = static_cast<int>(uv * 8388608.0 / 100000.0);
    if (signedValue > 8388607)
        signedValue = 8388607;
    if (signedValue < -8388608)
        signedValue = -8388608;

    int raw;
    if (signedValue >= 0) {
        raw = signedValue;
        out[0] = static_cast<unsigned char>((raw >> 16) & 0x7F);
    } else {
        raw = signedValue + 8388608;
        out[0] = static_cast<unsigned char>(0x80 | ((raw >> 16) & 0x7F));
    }
    out[1] = static_cast<unsigned char>((raw >> 8) & 0xFF);
    out[2] = static_cast<unsigned char>(raw & 0xFF);
}

QVector<QByteArray> SimFrameBuilder::build(const FrameReader::Result &input, int *simulatedEegSamples)
{
    QVector<QByteArray> output;

    if (input.kind == FrameReader::Kind::SingleEeg186) {
        output = input.frames;
        if (simulatedEegSamples)
            *simulatedEegSamples = 0;
        return output;
    }

    if (input.kind != FrameReader::Kind::AiEmotion74) {
        if (simulatedEegSamples)
            *simulatedEegSamples = 0;
        return output;
    }

    EegSim eeg;
    QByteArray pending;
    pending.reserve(120);

    for (const QByteArray &src : input.frames) {
        if (src.size() < 62)
            continue;

        // AIEmotion 74 字节帧：FF FE + 10 组 IR/Red(各 3 字节) + 12 字节状态。
        // 原始 PPG 为 500 Hz，隔点取样成 250 Hz，凑够 20 点形成单导脑电 186 字节帧。
        for (int i = 0; i < 10; i += 2) {
            const int offset = 2 + i * 6;
            pending.append(src[offset + 0]);
            pending.append(src[offset + 1]);
            pending.append(src[offset + 2]);
            pending.append(src[offset + 3]);
            pending.append(src[offset + 4]);
            pending.append(src[offset + 5]);

            if (pending.size() == 120) {
                QByteArray frame;
                frame.reserve(186);
                frame.append(static_cast<char>(0xFF));
                frame.append(static_cast<char>(0xF2));
                frame.append(static_cast<char>(80)); // 模拟电量
                frame.append(static_cast<char>(0));  // 电极接触良好
                frame.append(static_cast<char>(0x24)); // 36.5 ℃ -> 0x2480 / 256
                frame.append(static_cast<char>(0x80));
                frame.append(pending);

                unsigned char eegBytes[3] = {0, 0, 0};
                for (int s = 0; s < 20; ++s) {
                    encodeEegUv(eeg.next(), eegBytes);
                    frame.append(static_cast<char>(eegBytes[0]));
                    frame.append(static_cast<char>(eegBytes[1]));
                    frame.append(static_cast<char>(eegBytes[2]));
                }

                output.append(frame);
                pending.clear();
            }
        }
    }

    if (simulatedEegSamples)
        *simulatedEegSamples = eeg.sampleIndex;
    return output;
}
