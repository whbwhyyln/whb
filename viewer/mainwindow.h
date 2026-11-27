#pragma once

#include "framereader.h"
#include "singleeegapi.h"

#include <QMainWindow>
#include <QTimer>
#include <QVector>

class QComboBox;
class QLabel;
class QPushButton;
class QSlider;
class WaveformWidget;

class MainWindow : public QMainWindow
{
    Q_OBJECT
public:
    explicit MainWindow(QWidget *parent = nullptr);
    bool loadDataFile(const QString &path);

private slots:
    void openDylib();
    void openDataFile();
    void togglePlay();
    void replay();
    void seekTo(int frame);
    void exportCsv();
    void tick();

private:
    struct MetricSample {
        double time = 0.0;
        double hr = 0.0;
        double spo2 = 0.0;
        double pi = 0.0;
        double quality = -1.0;
        double attention = 0.0;
        double relaxation = 0.0;
        double fatigue = 0.0;
    };

    void buildUi();
    void setStatus(const QString &text);
    bool ensureLibrary(QString *error = nullptr);
    void resetSession();
    void updateMetricLabels();
    static QString fmt(double value, int digits, const QString &unit = QString());

    SingleEegApi m_api;
    FrameReader::Result m_source;
    QVector<QByteArray> m_frames;
    QVector<MetricSample> m_metrics;
    int m_frameIndex = 0;
    bool m_playing = false;
    int m_simulatedEegSamples = 0;

    QTimer m_playTimer;
    WaveformWidget *m_ppgWave = nullptr;
    WaveformWidget *m_eegWave = nullptr;
    QLabel *m_hrLabel = nullptr;
    QLabel *m_spo2Label = nullptr;
    QLabel *m_piLabel = nullptr;
    QLabel *m_qualityLabel = nullptr;
    QLabel *m_brainLabel = nullptr;
    QLabel *m_deviceLabel = nullptr;
    QLabel *m_statusLabel = nullptr;
    QLabel *m_timeLabel = nullptr;
    QSlider *m_seekSlider = nullptr;
    QComboBox *m_speedCombo = nullptr;
    QPushButton *m_playButton = nullptr;

    QString m_dataPath;
};
