#include "mainwindow.h"

#include "simframebuilder.h"
#include "waveformwidget.h"

#include <QCheckBox>
#include <QComboBox>
#include <QFile>
#include <QFileDialog>
#include <QFileInfo>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QMenu>
#include <QAction>
#include <QMenuBar>
#include <QMessageBox>
#include <QPushButton>
#include <QSlider>
#include <QStandardPaths>
#include <QTextStream>
#include <QVBoxLayout>

#include <cmath>

static QString mainWindowFmt(double value, int digits, const QString &unit)
{
    return QString::number(value, 'f', digits) + unit;
}

namespace {
QString validNumber(double v, double lo, double hi, int digits, const QString &unit)
{
    if (!std::isfinite(v) || v < lo || v > hi)
        return QStringLiteral("--");
    return mainWindowFmt(v, digits, unit);
}
}

QString MainWindow::fmt(double value, int digits, const QString &unit)
{
    return mainWindowFmt(value, digits, unit);
}

MainWindow::MainWindow(QWidget *parent)
    : QMainWindow(parent)
{
    setWindowTitle(QStringLiteral("SingleEeg 数据仿真查看器"));
    resize(1280, 860);
    buildUi();

    connect(&m_playTimer, &QTimer::timeout, this, &MainWindow::tick);

    QString error;
    if (!ensureLibrary(&error))
        setStatus(error);
    else
        setStatus(QStringLiteral("动态库已加载：%1。请打开数据文件。").arg(m_api.loadedPath()));
}

void MainWindow::buildUi()
{
    QWidget *central = new QWidget(this);
    setCentralWidget(central);
    QVBoxLayout *root = new QVBoxLayout(central);

    QMenuBar *menu = menuBar();
    QMenu *fileMenu = menu->addMenu(QStringLiteral("文件"));
    QAction *openLib = fileMenu->addAction(QStringLiteral("打开动态库…"));
    QAction *openFile = fileMenu->addAction(QStringLiteral("打开数据文件…"));
    QAction *exportAction = fileMenu->addAction(QStringLiteral("导出指标 CSV…"));
    connect(openLib, &QAction::triggered, this, &MainWindow::openDylib);
    connect(openFile, &QAction::triggered, this, &MainWindow::openDataFile);
    connect(exportAction, &QAction::triggered, this, &MainWindow::exportCsv);

    QHBoxLayout *toolbar = new QHBoxLayout();
    QPushButton *openLibBtn = new QPushButton(QStringLiteral("选择 dylib"));
    QPushButton *openFileBtn = new QPushButton(QStringLiteral("打开数据文件"));
    m_playButton = new QPushButton(QStringLiteral("播放"));
    QPushButton *replayBtn = new QPushButton(QStringLiteral("重播"));
    QPushButton *exportBtn = new QPushButton(QStringLiteral("导出 CSV"));
    m_speedCombo = new QComboBox();
    m_speedCombo->addItem(QStringLiteral("1×"), 1);
    m_speedCombo->addItem(QStringLiteral("2×"), 2);
    m_speedCombo->addItem(QStringLiteral("4×"), 4);
    m_speedCombo->addItem(QStringLiteral("8×"), 8);

    toolbar->addWidget(openLibBtn);
    toolbar->addWidget(openFileBtn);
    toolbar->addWidget(m_playButton);
    toolbar->addWidget(replayBtn);
    toolbar->addWidget(new QLabel(QStringLiteral("速度")));
    toolbar->addWidget(m_speedCombo);
    toolbar->addStretch(1);
    toolbar->addWidget(exportBtn);
    root->addLayout(toolbar);

    connect(openLibBtn, &QPushButton::clicked, this, &MainWindow::openDylib);
    connect(openFileBtn, &QPushButton::clicked, this, &MainWindow::openDataFile);
    connect(m_playButton, &QPushButton::clicked, this, &MainWindow::togglePlay);
    connect(replayBtn, &QPushButton::clicked, this, &MainWindow::replay);
    connect(exportBtn, &QPushButton::clicked, this, &MainWindow::exportCsv);
    connect(m_speedCombo, QOverload<int>::of(&QComboBox::currentIndexChanged), this, [this]() {
        if (m_playing) {
            const int speed = m_speedCombo->currentData().toInt();
            m_playTimer.start(qMax(10, 80 / speed));
        }
    });

    QGroupBox *metrics = new QGroupBox(QStringLiteral("实时指标"));
    QHBoxLayout *metricLayout = new QHBoxLayout(metrics);
    auto addMetric = [metricLayout](const QString &title, QLabel **out, const QString &color) {
        QWidget *card = new QWidget();
        card->setStyleSheet(QStringLiteral(
            "QWidget{background:#FFFFFF;border:1px solid #D9E4EE;border-radius:8px;}"
            "QLabel#title{color:#5B6B7A;font-size:12px;padding:8px 10px 0 10px;}"
            "QLabel#value{color:%1;font-size:24px;font-weight:600;padding:2px 10px 8px 10px;}")
            .arg(color));
        QVBoxLayout *vl = new QVBoxLayout(card);
        QLabel *t = new QLabel(title);
        t->setObjectName(QStringLiteral("title"));
        QLabel *v = new QLabel(QStringLiteral("--"));
        v->setObjectName(QStringLiteral("value"));
        vl->addWidget(t);
        vl->addWidget(v);
        *out = v;
        metricLayout->addWidget(card);
    };

    addMetric(QStringLiteral("心率 HR"), &m_hrLabel, QStringLiteral("#0E7BD8"));
    addMetric(QStringLiteral("血氧 SpO₂"), &m_spo2Label, QStringLiteral("#0AA58B"));
    addMetric(QStringLiteral("灌注指数 PI"), &m_piLabel, QStringLiteral("#7B61FF"));
    addMetric(QStringLiteral("PPG 质量"), &m_qualityLabel, QStringLiteral("#D97706"));
    root->addWidget(metrics);

    m_brainLabel = new QLabel(QStringLiteral("脑状态：--"));
    m_deviceLabel = new QLabel(QStringLiteral("设备：--"));
    m_brainLabel->setStyleSheet(QStringLiteral("color:#334E68;font-size:13px;"));
    m_deviceLabel->setStyleSheet(QStringLiteral("color:#334E68;font-size:13px;"));
    QHBoxLayout *infoLayout = new QHBoxLayout();
    infoLayout->addWidget(m_brainLabel);
    infoLayout->addWidget(m_deviceLabel);
    infoLayout->addStretch(1);
    root->addLayout(infoLayout);

    m_ppgWave = new WaveformWidget();
    m_ppgWave->setTitle(QStringLiteral("脉搏波 PPG · 红光 250 Hz"));
    m_ppgWave->setLineColor(QColor(0x0E, 0x7B, 0xD8));
    m_ppgWave->setWindowSeconds(10, 250);
    root->addWidget(m_ppgWave, 1);

    m_eegWave = new WaveformWidget();
    m_eegWave->setTitle(QStringLiteral("脑电 EEG · 250 Hz（源文件无 EEG 时为仿真）"));
    m_eegWave->setLineColor(QColor(0x0A, 0xA5, 0x8B));
    m_eegWave->setWindowSeconds(10, 250);
    root->addWidget(m_eegWave, 1);

    QHBoxLayout *seekLayout = new QHBoxLayout();
    m_seekSlider = new QSlider(Qt::Horizontal);
    m_timeLabel = new QLabel(QStringLiteral("00:00 / 00:00"));
    connect(m_seekSlider, &QSlider::sliderMoved, this, &MainWindow::seekTo);
    seekLayout->addWidget(new QLabel(QStringLiteral("进度")));
    seekLayout->addWidget(m_seekSlider, 1);
    seekLayout->addWidget(m_timeLabel);
    root->addLayout(seekLayout);

    m_statusLabel = new QLabel();
    m_statusLabel->setStyleSheet(QStringLiteral("color:#52687D;font-size:12px;"));
    root->addWidget(m_statusLabel);
}

void MainWindow::setStatus(const QString &text)
{
    m_statusLabel->setText(text);
}

bool MainWindow::ensureLibrary(QString *error)
{
    if (m_api.isValid())
        return true;

    const QStringList candidates = SingleEegApi::candidatePaths();
    for (const QString &path : candidates) {
        QString loadError;
        if (m_api.load(path, &loadError)) {
            if (!m_api.start(30, 0, &loadError)) {
                if (error)
                    *error = loadError;
                return false;
            }
            return true;
        }
    }

    if (error)
        *error = QStringLiteral("未找到 libSingleEeg.dylib。请设置 SINGLE_EEG_DYLD 或用菜单选择 dylib。");
    return false;
}

void MainWindow::openDylib()
{
    const QString path = QFileDialog::getOpenFileName(this,
        QStringLiteral("选择 libSingleEeg.dylib"), QString(),
        QStringLiteral("macOS 动态库 (*.dylib);;所有文件 (*)"));
    if (path.isEmpty())
        return;

    QString error;
    if (!m_api.load(path, &error) || !m_api.start(30, 0, &error)) {
        QMessageBox::warning(this, QStringLiteral("加载失败"), error);
        return;
    }
    resetSession();
    setStatus(QStringLiteral("已加载动态库：%1").arg(path));
}

void MainWindow::openDataFile()
{
    const QString dir = QStandardPaths::writableLocation(QStandardPaths::DownloadLocation);
    const QString path = QFileDialog::getOpenFileName(this,
        QStringLiteral("打开原始数据文件"), dir,
        QStringLiteral("数据文件 (*.csv *.txt);;CSV (*.csv);;文本数据 (*.txt);;所有文件 (*)"));
    if (!path.isEmpty())
        loadDataFile(path);
}

bool MainWindow::loadDataFile(const QString &path)
{
    m_dataPath = path;
    m_source = FrameReader::read(path);
    if (!m_source.error.isEmpty()) {
        QMessageBox::warning(this, QStringLiteral("读取失败"), m_source.error);
        return false;
    }

    m_frames = SimFrameBuilder::build(m_source, &m_simulatedEegSamples);
    if (m_frames.isEmpty()) {
        QMessageBox::warning(this, QStringLiteral("数据为空"), QStringLiteral("没有生成可播放的数据帧。"));
        return false;
    }

    if (!ensureLibrary()) {
        QMessageBox::warning(this, QStringLiteral("动态库未加载"),
                             QStringLiteral("已读取数据，但未找到 libSingleEeg.dylib，无法计算指标。"));
        return false;
    }

    resetSession();
    const QString kind = m_source.kind == FrameReader::Kind::AiEmotion74
                       ? QStringLiteral("AIEmotion 74 字节帧（EEG 仿真）")
                       : QStringLiteral("单导脑电 186 字节帧（真实 EEG）");
    setStatus(QStringLiteral("%1：源文件 %2 帧，仿真输入 %3 帧，模拟 EEG 样点 %4，坏行 %5，重同步 %6")
              .arg(kind).arg(m_source.frames.size()).arg(m_frames.size())
              .arg(m_simulatedEegSamples).arg(m_source.badLines).arg(m_source.resyncCount));

    m_playing = true;
    m_playButton->setText(QStringLiteral("暂停"));
    const int speed = m_speedCombo->currentData().toInt();
    m_playTimer.start(qMax(10, 80 / speed));
    return true;
}

void MainWindow::resetSession()
{
    m_playing = false;
    m_playTimer.stop();
    m_playButton->setText(QStringLiteral("播放"));
    m_frameIndex = 0;
    m_metrics.clear();
    m_ppgWave->clear();
    m_eegWave->clear();
    m_seekSlider->setRange(0, m_frames.size());
    m_seekSlider->setValue(0);
    m_timeLabel->setText(QStringLiteral("00:00 / %1").arg(fmt(m_frames.size() * 0.08, 0, QStringLiteral(" 秒"))));
    updateMetricLabels();

    if (m_api.isValid()) {
        QString error;
        m_api.start(30, 0, &error);
    }
}

void MainWindow::togglePlay()
{
    if (m_frames.isEmpty()) {
        setStatus(QStringLiteral("请先打开数据文件。"));
        return;
    }
    if (!m_api.isValid() && !ensureLibrary()) {
        setStatus(QStringLiteral("未加载 libSingleEeg.dylib，无法运行算法。"));
        return;
    }

    m_playing = !m_playing;
    if (m_playing) {
        const int speed = m_speedCombo->currentData().toInt();
        m_playTimer.start(qMax(10, 80 / speed));
        m_playButton->setText(QStringLiteral("暂停"));
    } else {
        m_playTimer.stop();
        m_playButton->setText(QStringLiteral("播放"));
    }
}

void MainWindow::replay()
{
    if (m_frames.isEmpty())
        return;
    resetSession();
    m_playing = true;
    m_playButton->setText(QStringLiteral("暂停"));
    const int speed = m_speedCombo->currentData().toInt();
    m_playTimer.start(qMax(10, 80 / speed));
}

void MainWindow::seekTo(int frame)
{
    if (m_frames.isEmpty() || frame < 0 || frame > m_frames.size())
        return;

    m_playTimer.stop();
    m_playing = false;
    m_playButton->setText(QStringLiteral("播放"));

    resetSession();
    double red[20], ir[20], eeg[20], temp[20];
    SingleEegApi::Index idx;
    for (int i = 0; i < frame; ++i)
        m_api.transData2(m_frames.at(i), red, ir, eeg, temp, &idx);

    m_frameIndex = frame;
    m_seekSlider->setValue(frame);
    m_timeLabel->setText(QStringLiteral("%1 / %2")
        .arg(fmt(frame * 0.08, 1, QStringLiteral(" 秒")))
        .arg(fmt(m_frames.size() * 0.08, 1, QStringLiteral(" 秒"))));
    updateMetricLabels();
}

void MainWindow::tick()
{
    if (!m_api.isValid() || m_frameIndex >= m_frames.size()) {
        m_playTimer.stop();
        m_playing = false;
        m_playButton->setText(QStringLiteral("播放"));
        return;
    }

    double red[20] = {0}, ir[20] = {0}, eeg[20] = {0}, temp[20] = {0};
    SingleEegApi::Index frameIndex;
    m_api.transData2(m_frames.at(m_frameIndex), red, ir, eeg, temp, &frameIndex);

    m_ppgWave->appendSamples(red, 20);
    m_eegWave->appendSamples(eeg, 20);

    const SingleEegApi::Index live = m_api.readIndex();
    MetricSample sample;
    sample.time = m_frameIndex * 0.08;
    sample.hr = live.hr;
    sample.spo2 = live.spo2;
    sample.pi = live.pi;
    sample.quality = m_api.ppgQuality();
    if (m_frameIndex % 5 == 0) {
        const SingleEegApi::Brain brain = m_api.readBrain();
        sample.attention = brain.attention;
        sample.relaxation = brain.relaxation;
        sample.fatigue = brain.fatigue;
    } else if (!m_metrics.isEmpty()) {
        sample.attention = m_metrics.last().attention;
        sample.relaxation = m_metrics.last().relaxation;
        sample.fatigue = m_metrics.last().fatigue;
    }
    m_metrics.append(sample);

    ++m_frameIndex;
    m_seekSlider->setValue(m_frameIndex);
    m_timeLabel->setText(QStringLiteral("%1 / %2")
        .arg(fmt(m_frameIndex * 0.08, 1, QStringLiteral(" 秒")))
        .arg(fmt(m_frames.size() * 0.08, 1, QStringLiteral(" 秒"))));
    updateMetricLabels();
}

void MainWindow::updateMetricLabels()
{
    if (m_metrics.isEmpty()) {
        m_hrLabel->setText(QStringLiteral("--"));
        m_spo2Label->setText(QStringLiteral("--"));
        m_piLabel->setText(QStringLiteral("--"));
        m_qualityLabel->setText(QStringLiteral("--"));
        m_brainLabel->setText(QStringLiteral("脑状态：--"));
        m_deviceLabel->setText(QStringLiteral("设备：--"));
        return;
    }

    const MetricSample s = m_metrics.last();
    m_hrLabel->setText(validNumber(s.hr, 20.0, 250.0, 0, QStringLiteral(" bpm")));
    m_spo2Label->setText(validNumber(s.spo2, 50.0, 100.0, 1, QStringLiteral(" %")));
    m_piLabel->setText(validNumber(s.pi, 0.0, 50.0, 2, QString()));
    m_qualityLabel->setText(validNumber(s.quality, 0.0, 100.0, 0, QStringLiteral(" /100")));

    auto brainValue = [](double v) {
        if (!std::isfinite(v) || v < 0.0 || v > 100.0)
            return QStringLiteral("--");
        return QString::number(v, 'f', 0);
    };
    m_brainLabel->setText(QStringLiteral("专注度 %1 · 放松度 %2 · 疲劳 %3")
        .arg(brainValue(s.attention), brainValue(s.relaxation), brainValue(s.fatigue)));

    const QString kind = m_source.kind == FrameReader::Kind::AiEmotion74
                       ? QStringLiteral("数据=AIEmotion/EEG=仿真")
                       : QStringLiteral("数据=单导脑电/原始");
    m_deviceLabel->setText(QStringLiteral("%1 · 帧 %2/%3 · 库=%4")
        .arg(kind)
        .arg(m_frameIndex)
        .arg(m_frames.size())
        .arg(QFileInfo(m_api.loadedPath()).fileName()));
}

void MainWindow::exportCsv()
{
    if (m_metrics.isEmpty()) {
        setStatus(QStringLiteral("暂无指标可导出。"));
        return;
    }
    const QString path = QFileDialog::getSaveFileName(this,
        QStringLiteral("导出指标 CSV"),
        QStandardPaths::writableLocation(QStandardPaths::DownloadLocation) + QStringLiteral("/single_eeg_metrics.csv"),
        QStringLiteral("CSV (*.csv)"));
    if (path.isEmpty())
        return;

    QFile file(path);
    if (!file.open(QIODevice::WriteOnly | QIODevice::Text)) {
        QMessageBox::warning(this, QStringLiteral("导出失败"), file.errorString());
        return;
    }
    QTextStream out(&file);
    out << QStringLiteral("time_s,hr_bpm,spo2_pct,pi,ppg_quality,attention,relaxation,fatigue\n");
    for (const MetricSample &s : m_metrics) {
        out << QString::number(s.time, 'f', 2) << ','
            << QString::number(s.hr, 'f', 2) << ','
            << QString::number(s.spo2, 'f', 2) << ','
            << QString::number(s.pi, 'f', 4) << ','
            << QString::number(s.quality, 'f', 2) << ','
            << QString::number(s.attention, 'f', 2) << ','
            << QString::number(s.relaxation, 'f', 2) << ','
            << QString::number(s.fatigue, 'f', 2) << '\n';
    }
    setStatus(QStringLiteral("已导出：%1").arg(path));
}
