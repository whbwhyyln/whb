#include "singleeegapi.h"

#include <QCoreApplication>
#include <QDir>
#include <QFileInfo>

#include <cmath>

SingleEegApi::~SingleEegApi()
{
    stop();
}

QStringList SingleEegApi::candidatePaths()
{
    QStringList paths;
    const QByteArray envPath = qgetenv("SINGLE_EEG_DYLD");
    if (!envPath.isEmpty())
        paths << QString::fromLocal8Bit(envPath);

    const QString appDir = QCoreApplication::applicationDirPath();
    paths << appDir + QStringLiteral("/../Frameworks/libSingleEeg.dylib")
          << appDir + QStringLiteral("/libSingleEeg.dylib")
          << appDir + QStringLiteral("/../lib/libSingleEeg.dylib")
          << QDir::currentPath() + QStringLiteral("/libSingleEeg.dylib")
          << QDir::currentPath() + QStringLiteral("/../out/macos-arm64/lib/libSingleEeg.dylib")
          << QDir::currentPath() + QStringLiteral("/../out/macos-x86_64/lib/libSingleEeg.dylib");

    QStringList out;
    for (const QString &p : paths) {
        const QString clean = QDir::cleanPath(p);
        if (QFileInfo::exists(clean) && !out.contains(clean))
            out << clean;
    }
    return out;
}

template <class T>
bool SingleEegApi::bind(T &fn, const char *name, QString *error)
{
    fn = reinterpret_cast<T>(m_lib.resolve(name));
    if (!fn && error)
        error->append(QStringLiteral("缺少符号 %1\n").arg(QString::fromLatin1(name)));
    return fn != nullptr;
}

bool SingleEegApi::load(const QString &path, QString *error)
{
    stop();
    if (m_lib.isLoaded())
        m_lib.unload();

    m_lib.setFileName(path);
    if (!m_lib.load()) {
        if (error)
            *error = QStringLiteral("无法加载动态库：%1\n%2").arg(path, m_lib.errorString());
        return false;
    }

    QString missing;
    bool ok = true;
    ok &= bind(fnCreate, "SingleEeg_Create", &missing);
    ok &= bind(fnDestroy, "SingleEeg_Destroy", &missing);
    ok &= bind(fnSetStart, "SingleEeg_setStart", &missing);
    ok &= bind(fnSetUserInfo, "SingleEeg_SetUserInfo", &missing);
    ok &= bind(fnTransData2, "SingleEeg_TransData2", &missing);
    ok &= bind(fnGetRealTimeIndex, "SingleEeg_getRealTimeIndex", &missing);
    ok &= bind(fnGetBrainIndex, "SingleEeg_getBrainIndex", &missing);
    ok &= bind(fnGetPpgQuality, "SingleEeg_getPpgAnalysisQuality", &missing);

    bind(fnSetOcularRemoval, "SingleEeg_setEegOcularRemoval", nullptr);
    bind(fnSetPpgLowPass, "SingleEeg_setPPGOutputLowPass", nullptr);
    bind(fnSetPpgHighPass, "SingleEeg_setPPGOutputHighPass", nullptr);
    bind(fnSetEegBandPass, "SingleEeg_setEEGOutputBandPass", nullptr);

    if (!ok) {
        if (error)
            *error = QStringLiteral("动态库符号不完整：\n%1").arg(missing);
        m_lib.unload();
        return false;
    }

    m_path = path;
    return true;
}

bool SingleEegApi::isValid() const
{
    return m_lib.isLoaded() && m_handle != 0 && fnTransData2 && fnGetRealTimeIndex;
}

QString SingleEegApi::loadedPath() const
{
    return m_path;
}

bool SingleEegApi::start(int age, int sex, QString *error)
{
    if (!m_lib.isLoaded() || !fnCreate) {
        if (error)
            *error = QStringLiteral("动态库尚未加载");
        return false;
    }

    stop();
    m_handle = fnCreate();
    if (!m_handle) {
        if (error)
            *error = QStringLiteral("SingleEeg_Create 失败");
        return false;
    }

    if (fnSetOcularRemoval)
        fnSetOcularRemoval(m_handle, 1);
    if (fnSetPpgLowPass)
        fnSetPpgLowPass(m_handle, 1, 5.0f);
    if (fnSetPpgHighPass)
        fnSetPpgHighPass(m_handle, 1, 0.1f);
    if (fnSetEegBandPass)
        fnSetEegBandPass(m_handle, 1, 3.0f, 40.0f);

    fnSetUserInfo(m_handle, age, sex);
    fnSetStart(m_handle);
    return true;
}

void SingleEegApi::stop()
{
    if (m_handle && fnDestroy)
        fnDestroy(m_handle);
    m_handle = 0;
}

void SingleEegApi::transData2(const QByteArray &frame,
                              double *redPpg, double *irPpg, double *eeg,
                              double *temp, Index *index)
{
    if (!isValid() || frame.size() != 186) {
        for (int i = 0; i < 20; ++i) {
            redPpg[i] = irPpg[i] = eeg[i] = temp[i] = 0.0;
        }
        return;
    }

    QByteArray copy = frame;
    double state[3] = {0.0, 0.0, 0.0};
    fnTransData2(m_handle,
                 reinterpret_cast<unsigned char *>(copy.data()),
                 copy.size(),
                 redPpg, irPpg, eeg, temp, state);

    if (index) {
        index->hr = state[0];
        index->spo2 = state[1];
        index->pi = state[2];
    }
}

SingleEegApi::Index SingleEegApi::readIndex() const
{
    Index out;
    if (!isValid())
        return out;
    double v[3] = {0.0, 0.0, 0.0};
    fnGetRealTimeIndex(m_handle, v);
    out.hr = v[0];
    out.spo2 = v[1];
    out.pi = v[2];
    return out;
}

SingleEegApi::Brain SingleEegApi::readBrain() const
{
    Brain out;
    if (!isValid())
        return out;
    double energy[8] = {0.0};
    double brain[4] = {0.0};
    fnGetBrainIndex(m_handle, energy, brain);
    out.attention = brain[0];
    out.relaxation = brain[1];
    out.fatigue = brain[3];
    for (int i = 0; i < 8; ++i)
        out.bands.append(energy[i]);
    return out;
}

float SingleEegApi::ppgQuality() const
{
    if (!isValid() || !fnGetPpgQuality)
        return -1.0f;
    return fnGetPpgQuality(m_handle);
}
