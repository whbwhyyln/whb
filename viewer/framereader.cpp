#include "framereader.h"

#include <QDateTime>
#include <QFile>
#include <QFileInfo>
#include <QStringList>
#include <QTextStream>

namespace {
bool isHeader(const QVector<unsigned char> &bytes, int pos, unsigned char a, unsigned char b)
{
    return pos >= 0 && pos + 1 < bytes.size() && bytes[pos] == a && bytes[pos + 1] == b;
}

int firstHeader(const QVector<unsigned char> &bytes, unsigned char a, unsigned char b)
{
    for (int i = 0; i + 1 < bytes.size(); ++i) {
        if (bytes[i] == a && bytes[i + 1] == b)
            return i;
    }
    return -1;
}

QByteArray hexToBytes(QString text)
{
    text = text.trimmed();
    if (text.size() >= 2 && text.startsWith('"') && text.endsWith('"'))
        text = text.mid(1, text.size() - 2);
    if (text.startsWith(QStringLiteral("0x"), Qt::CaseInsensitive))
        text = text.mid(2);
    if (text.isEmpty() || (text.size() % 2) != 0)
        return QByteArray();

    QByteArray out;
    out.reserve(text.size() / 2);
    for (int i = 0; i < text.size(); i += 2) {
        bool ok = false;
        const int v = text.mid(i, 2).toInt(&ok, 16);
        if (!ok)
            return QByteArray();
        out.append(static_cast<char>(v));
    }
    return out;
}

qint64 parseTimestampMs(const QString &text)
{
    const QDateTime dt = QDateTime::fromString(text.trimmed(), Qt::ISODateWithMs);
    return dt.isValid() ? dt.toMSecsSinceEpoch() : -1;
}
}

FrameReader::Result FrameReader::read(const QString &filePath)
{
    Result result;
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly | QIODevice::Text)) {
        result.error = QStringLiteral("无法打开文件：%1").arg(file.errorString());
        return result;
    }

    QStringList lines;
    QTextStream in(&file);
    while (!in.atEnd()) {
        const QString line = in.readLine().trimmed();
        if (!line.isEmpty())
            lines.append(line);
    }

    const bool looksCsv = QFileInfo(filePath).suffix().compare(QStringLiteral("csv"), Qt::CaseInsensitive) == 0
                       || (!lines.isEmpty() && lines.first().contains(QStringLiteral("frame_hex"), Qt::CaseInsensitive));

    if (looksCsv) {
        result.kind = Kind::SingleEeg186;
        qint64 base = -1;
        for (int i = 0; i < lines.size(); ++i) {
            const QString line = lines.at(i);
            if (i == 0 && line.contains(QStringLiteral("frame_hex"), Qt::CaseInsensitive))
                continue;

            const QStringList cols = line.split(',');
            if (cols.size() < 2) {
                ++result.badLines;
                continue;
            }

            const QByteArray frame = hexToBytes(cols.at(1));
            if (frame.size() != 186
                || static_cast<unsigned char>(frame[0]) != 0xFF
                || static_cast<unsigned char>(frame[1]) != 0xF2) {
                ++result.badLines;
                continue;
            }

            result.frames.append(frame);
            result.totalBytes += frame.size();

            const qint64 t = parseTimestampMs(cols.at(0));
            if (t >= 0 && base < 0)
                base = t;
            result.timestampsMs.append(t >= 0 && base >= 0 ? t - base : -1);
        }

        if (result.frames.isEmpty())
            result.error = QStringLiteral("CSV 中未找到有效的 186 字节 FF F2 帧");
        return result;
    }

    QVector<unsigned char> bytes;
    bytes.reserve(1024 * 1024);
    for (const QString &line : lines) {
        bool ok = false;
        const int v = line.toInt(&ok, 10);
        if (!ok || v < 0 || v > 255) {
            ++result.badLines;
            continue;
        }
        bytes.append(static_cast<unsigned char>(v));
    }
    result.totalBytes = bytes.size();

    const int ffe = firstHeader(bytes, 0xFF, 0xFE);
    const int ff2 = firstHeader(bytes, 0xFF, 0xF2);

    int header = -1;
    int frameSize = 0;
    unsigned char h0 = 0;
    unsigned char h1 = 0;

    if (ffe >= 0 && (ff2 < 0 || ffe <= ff2)) {
        header = ffe;
        frameSize = 74;
        h0 = 0xFF;
        h1 = 0xFE;
        result.kind = Kind::AiEmotion74;
    } else if (ff2 >= 0) {
        header = ff2;
        frameSize = 186;
        h0 = 0xFF;
        h1 = 0xF2;
        result.kind = Kind::SingleEeg186;
    } else {
        result.error = QStringLiteral("未找到 FF FE 或 FF F2 帧头");
        return result;
    }

    int pos = header;
    while (pos + frameSize <= bytes.size()) {
        QByteArray frame(reinterpret_cast<const char *>(bytes.constData() + pos), frameSize);
        result.frames.append(frame);
        result.timestampsMs.append(-1);

        int next = pos + frameSize;
        if (isHeader(bytes, next, h0, h1)) {
            pos = next;
            continue;
        }

        int found = -1;
        for (int i = pos + 1; i + 1 < bytes.size(); ++i) {
            if (isHeader(bytes, i, h0, h1)) {
                found = i;
                break;
            }
        }
        if (found < 0)
            break;
        ++result.resyncCount;
        pos = found;
    }

    if (result.frames.isEmpty())
        result.error = QStringLiteral("未解析出完整数据帧");
    return result;
}
