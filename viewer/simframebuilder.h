#pragma once

#include "framereader.h"

#include <QVector>

class SimFrameBuilder
{
public:
    static QVector<QByteArray> build(const FrameReader::Result &input, int *simulatedEegSamples = nullptr);

private:
    static void encodeEegUv(double uv, unsigned char *out);
};
