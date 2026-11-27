#include "mainwindow.h"

#include <QApplication>
#include <QDir>
#include <QFileInfo>
#include <QMetaObject>
#include <QStringList>

int main(int argc, char *argv[])
{
    QApplication app(argc, argv);
    app.setOrganizationName(QStringLiteral("XYShare"));
    app.setApplicationName(QStringLiteral("SingleEegViewer"));

    QString dylib;
    QString dataFile;
    const QStringList args = app.arguments();
    for (int i = 1; i < args.size(); ++i) {
        if (args.at(i) == QStringLiteral("--dylib") && i + 1 < args.size())
            dylib = args.at(++i);
        else if (args.at(i) == QStringLiteral("--file") && i + 1 < args.size())
            dataFile = args.at(++i);
        else if (!args.at(i).startsWith(QStringLiteral("--")) && dataFile.isEmpty())
            dataFile = args.at(i);
    }

    if (!dylib.isEmpty())
        qputenv("SINGLE_EEG_DYLD", dylib.toLocal8Bit());

    MainWindow w;
    w.show();

    if (!dataFile.isEmpty() && QFileInfo::exists(dataFile)) {
        // 通过事件循环后再加载，确保窗口已经完成初始化。
        QMetaObject::invokeMethod(&w, [&w, dataFile]() {
            w.loadDataFile(dataFile);
        }, Qt::QueuedConnection);
    }

    return app.exec();
}
