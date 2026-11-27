#pragma once

#include <QByteArray>
#include <QLibrary>
#include <QString>
#include <QVector>
#include <cstdint>

class SingleEegApi
{
public:
    using Handle = quint64;

    struct Index {
        double hr = 0.0;
        double spo2 = 0.0;
        double pi = 0.0;
    };

    struct Brain {
        double attention = 0.0;
        double relaxation = 0.0;
        double fatigue = 0.0;
        QVector<double> bands;
    };

    ~SingleEegApi();

    static QStringList candidatePaths();
    bool load(const QString &path, QString *error = nullptr);
    bool isValid() const;
    QString loadedPath() const;

    bool start(int age = 30, int sex = 0, QString *error = nullptr);
    void stop();

    void transData2(const QByteArray &frame,
                    double *redPpg, double *irPpg, double *eeg,
                    double *temp, Index *index);
    Index readIndex() const;
    Brain readBrain() const;
    float ppgQuality() const;

private:
    template <class T>
    bool bind(T &fn, const char *name, QString *error);

    QLibrary m_lib;
    QString m_path;
    Handle m_handle = 0;

    Handle (*fnCreate)(void) = nullptr;
    int (*fnDestroy)(Handle) = nullptr;
    void (*fnSetStart)(Handle) = nullptr;
    void (*fnSetUserInfo)(Handle, int, int) = nullptr;
    void (*fnTransData2)(Handle, unsigned char *, int, double *, double *, double *, double *, double *) = nullptr;
    void (*fnGetRealTimeIndex)(Handle, double *) = nullptr;
    void (*fnGetBrainIndex)(Handle, double *, double *) = nullptr;
    float (*fnGetPpgQuality)(Handle) = nullptr;
    int (*fnSetOcularRemoval)(Handle, int) = nullptr;
    int (*fnSetPpgLowPass)(Handle, int, float) = nullptr;
    int (*fnSetPpgHighPass)(Handle, int, float) = nullptr;
    int (*fnSetEegBandPass)(Handle, int, float, float) = nullptr;
};
