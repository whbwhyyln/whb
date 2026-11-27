#pragma once

#include <QColor>
#include <QVector>
#include <QWidget>

class WaveformWidget : public QWidget
{
    Q_OBJECT
public:
    explicit WaveformWidget(QWidget *parent = nullptr);

    void setSamples(const QVector<double> &samples);
    void appendSamples(const double *values, int count);
    void setWindowSeconds(int seconds, int sampleRate);
    void setLineColor(const QColor &color);
    void setTitle(const QString &title);
    void clear();

protected:
    void paintEvent(QPaintEvent *event) override;

private:
    QVector<double> m_samples;
    QColor m_color {0x12, 0x7C, 0xD8};
    QString m_title;
    int m_sampleRate = 250;
    int m_windowSeconds = 10;
};
