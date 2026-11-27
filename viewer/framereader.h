#pragma once

#include <QByteArray>
#include <QString>
#include <QVector>
#include <QtGlobal>

class FrameReader
{
public:
    enum class Kind {
        Unknown,
        AiEmotion74,
        SingleEeg186
    };

    struct Result {
        Kind kind = Kind::Unknown;
        QVector<QByteArray> frames;
        QVector<qint64> timestampsMs;
        int totalBytes = 0;
        int badLines = 0;
        int resyncCount = 0;
        QString error;
    };

    static Result read(const QString &filePath);
};
