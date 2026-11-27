#include "waveformwidget.h"

#include <QPainter>
#include <QPaintEvent>

#include <cmath>

WaveformWidget::WaveformWidget(QWidget *parent)
    : QWidget(parent)
{
    setMinimumHeight(180);
    setAutoFillBackground(true);
    QPalette pal = palette();
    pal.setColor(QPalette::Window, QColor(0xF7, 0xFA, 0xFD));
    setPalette(pal);
}

void WaveformWidget::setSamples(const QVector<double> &samples)
{
    m_samples = samples;
    update();
}

void WaveformWidget::appendSamples(const double *values, int count)
{
    if (!values || count <= 0)
        return;
    const int maxCount = m_sampleRate * m_windowSeconds;
    for (int i = 0; i < count; ++i)
        m_samples.append(values[i]);
    while (m_samples.size() > maxCount)
        m_samples.remove(0, m_samples.size() - maxCount);
    update();
}

void WaveformWidget::setWindowSeconds(int seconds, int sampleRate)
{
    m_windowSeconds = qMax(1, seconds);
    m_sampleRate = qMax(1, sampleRate);
    const int maxCount = m_sampleRate * m_windowSeconds;
    while (m_samples.size() > maxCount)
        m_samples.remove(0, m_samples.size() - maxCount);
    update();
}

void WaveformWidget::setLineColor(const QColor &color)
{
    m_color = color;
    update();
}

void WaveformWidget::setTitle(const QString &title)
{
    m_title = title;
    update();
}

void WaveformWidget::clear()
{
    m_samples.clear();
    update();
}

void WaveformWidget::paintEvent(QPaintEvent *)
{
    QPainter p(this);
    p.setRenderHint(QPainter::Antialiasing, true);

    const QRect r = rect().adjusted(1, 1, -1, -1);
    p.fillRect(r, QColor(0xF7, 0xFA, 0xFD));
    p.setPen(QPen(QColor(0xD8, 0xE2, 0xEC), 1));
    p.drawRect(r);

    p.setPen(QColor(0xA8, 0xB8, 0xC8));
    QFont f = p.font();
    f.setBold(true);
    p.setFont(f);
    p.drawText(r.adjusted(10, 6, -10, -6), Qt::AlignTop | Qt::AlignLeft, m_title);

    if (m_samples.isEmpty()) {
        p.setPen(QColor(0x7A, 0x8A, 0x9A));
        p.drawText(r, Qt::AlignCenter, QStringLiteral("等待数据…"));
        return;
    }

    const int top = 34;
    const int bottom = 16;
    const int h = r.height() - top - bottom;
    const int left = 10;
    const int w = r.width() - 20;

    double min = m_samples.front();
    double max = m_samples.front();
    for (double v : m_samples) {
        if (!std::isfinite(v))
            continue;
        min = qMin(min, v);
        max = qMax(max, v);
    }
    if (!std::isfinite(min) || !std::isfinite(max)) {
        min = -1.0;
        max = 1.0;
    }
    if (qFuzzyCompare(min, max)) {
        min -= 1.0;
        max += 1.0;
    }
    const double span = max - min;
    min -= span * 0.08;
    max += span * 0.08;

    p.setPen(QPen(QColor(0xE2, 0xE9, 0xF0), 1, Qt::DashLine));
    for (int i = 1; i < 4; ++i) {
        const int y = r.top() + top + h * i / 4;
        p.drawLine(r.left() + left, y, r.right() - left, y);
    }

    p.setPen(QPen(m_color, 1.6));
    const int n = m_samples.size();
    for (int i = 1; i < n; ++i) {
        const double a = m_samples.at(i - 1);
        const double b = m_samples.at(i);
        if (!std::isfinite(a) || !std::isfinite(b))
            continue;
        const int x1 = r.left() + left + static_cast<int>((i - 1) * static_cast<double>(w) / qMax(1, n - 1));
        const int x2 = r.left() + left + static_cast<int>(i * static_cast<double>(w) / qMax(1, n - 1));
        const int y1 = r.top() + top + static_cast<int>((max - a) * h / (max - min));
        const int y2 = r.top() + top + static_cast<int>((max - b) * h / (max - min));
        p.drawLine(x1, y1, x2, y2);
    }

    p.setPen(QColor(0x5A, 0x6A, 0x7A));
    p.drawText(r.adjusted(10, 0, -10, -4), Qt::AlignBottom | Qt::AlignLeft,
               QStringLiteral("%1 点 / %2 秒").arg(n).arg(m_windowSeconds));
}
