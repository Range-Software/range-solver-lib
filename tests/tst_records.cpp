#include <QtTest>
#include <QTemporaryDir>

#include <rml_file_utils.h>
#include <rml_model.h>

#include "rsolvergeneric.h"

class TestRecords : public QObject
{
    Q_OBJECT

private slots:

    void updateOldRecords();
};

//! Records get the new times, records which will be computed again are removed and the model file does not change.
void TestRecords::updateOldRecords()
{
    QTemporaryDir dir;
    const QString fileName = dir.filePath("Beam.rbm");

    RModel model;
    model.getTimeSolver().setEnabled(true);
    model.getTimeSolver().setTimes({0.0,1.0,2.0});
    for (uint i=0;i<3;i++)
    {
        model.getTimeSolver().setCurrentTimeStep(i);
        model.write(fileName);
    }
    // Record of an older version, and result of a steady-state solution of an older version.
    QVERIFY(QFile::rename(dir.filePath("Beam-00000001.rbm"),dir.filePath("Beam-00001.rbm")));
    QVERIFY(QFile::copy(fileName,dir.filePath("Beam-00000.rbm")));

    model.setName("Model file");
    model.write(fileName,false);

    // Continue with the third step.
    model.getTimeSolver().setTimes({0.0,1.0,5.0});
    model.getTimeSolver().setCurrentTimeStep(2);
    RSolverGeneric::updateOldRecords(model.getTimeSolver(),fileName);

    QCOMPARE(QDir(dir.path()).entryList(QDir::Files,QDir::Name),
             QStringList({"Beam-00000.rbm","Beam-00000001.rbm","Beam-00000002.rbm","Beam.rbm"}));

    RModel readModel;
    readModel.read(fileName);
    QCOMPARE(readModel.getName(), QString("Model file"));
    for (uint i=0;i<2;i++)
    {
        RModel record;
        record.read(RFileUtils::getFileNameWithTimeStep(fileName,i+1));
        QCOMPARE(record.getTimeSolver().getCurrentTimeStep(), i);
        QCOMPARE(record.getTimeSolver().getTimes(), std::vector<double>({0.0,1.0,5.0}));
    }
}

QTEST_APPLESS_MAIN(TestRecords)

#include "tst_records.moc"
