#include <QTest>

#include <cmath>

#include "rmatrixsolver.h"
#include "rml_matrix_solver_conf.h"
#include "rml_sparse_matrix.h"
#include "rbl_logger.h"
#include "rbl_rvector.h"

namespace
{
constexpr double tol = 1.0e-6;

RMatrixSolverConf makeCgConf()
{
    RMatrixSolverConf conf(RMatrixSolverConf::CG);
    conf.setNInnerIterations(1000);
    conf.setNOuterIterations(1000);
    conf.setSolverCvgValue(1.0e-13);
    conf.setOutputFrequency(0);
    return conf;
}

//! Bar of n springs in a row, fixed before its first node if requested. Unknowns are
//! displacements.
RSparseMatrix makeBar(uint n, bool fixed, double stiffness = 1.0)
{
    RSparseMatrix a;
    a.setNRows(n);
    for (uint i=0;i<n;i++)
    {
        const bool first = (i == 0);
        const bool last = (i == n-1);
        a.addValue(i,i,((first && !fixed) || last) ? stiffness : 2.0*stiffness);
        if (!first)
        {
            a.addValue(i,i-1,-stiffness);
        }
        if (!last)
        {
            a.addValue(i,i+1,-stiffness);
        }
    }
    return a;
}

QStringList solverWarnings;

void collectSolverWarnings(const RMessage &message)
{
    if (message.getType() == RMessage::Warning)
    {
        solverWarnings.append(message);
    }
}

//! Solve and return warnings of the solver.
QStringList solveWithWarnings(const RMatrixSolverConf &conf, const RSparseMatrix &a, const RRVector &b, RRVector &x)
{
    solverWarnings.clear();
    RLogger::getInstance().setLogHandler(collectSolverWarnings);
    RMatrixSolver solver(conf);
    solver.solve(a,b,x);
    RLogger::getInstance().setLogHandler(nullptr);
    return solverWarnings;
}

double findRelativeResidual(const RSparseMatrix &a, const RRVector &b, const RRVector &x)
{
    RRVector ax;
    RSparseMatrix::mlt(a,x,ax);
    double rn = 0.0;
    double bn = 0.0;
    for (uint i=0;i<b.getNRows();i++)
    {
        rn += (b[i]-ax[i])*(b[i]-ax[i]);
        bn += b[i]*b[i];
    }
    return std::sqrt(rn/bn);
}
}

class TestMatrixSolver : public QObject
{
    Q_OBJECT

private slots:

    void solveSymmetricPositiveDefinite();
    void solveDiagonalSystem();
    void errorIsRelativeToRightHandSide_data();
    void errorIsRelativeToRightHandSide();
    void constantResidualIsNotConvergence();
    void smallMatrixValuesConverge();
    void zeroRightHandSideKeepsSolution();
    void iterationLimitIsReported_data();
    void iterationLimitIsReported();
    void defaultGmresSolvesLongBar();
    void innerIterationsFitIntoMemory();
};

void TestMatrixSolver::solveSymmetricPositiveDefinite()
{
    // A = [[4,1],[1,3]], b = [1,2]  ->  x = [1/11, 7/11].
    RSparseMatrix a;
    a.setNRows(2);
    a.addValue(0, 0, 4.0);
    a.addValue(0, 1, 1.0);
    a.addValue(1, 0, 1.0);
    a.addValue(1, 1, 3.0);

    RRVector b(2, 0.0);
    b[0] = 1.0;
    b[1] = 2.0;

    RRVector x;
    RMatrixSolver solver(makeCgConf());
    solver.solve(a, b, x);

    QCOMPARE(x.getNRows(), 2u);
    QVERIFY(qAbs(x[0] - 1.0 / 11.0) < tol);
    QVERIFY(qAbs(x[1] - 7.0 / 11.0) < tol);
}

void TestMatrixSolver::solveDiagonalSystem()
{
    // Diagonal A trivially gives x[i] = b[i] / A[i][i].
    RSparseMatrix a;
    a.setNRows(3);
    a.addValue(0, 0, 2.0);
    a.addValue(1, 1, 4.0);
    a.addValue(2, 2, 5.0);

    RRVector b(3, 0.0);
    b[0] = 6.0;
    b[1] = 8.0;
    b[2] = 10.0;

    RRVector x;
    RMatrixSolver solver(makeCgConf());
    solver.solve(a, b, x);

    QVERIFY(qAbs(x[0] - 3.0) < tol);
    QVERIFY(qAbs(x[1] - 2.0) < tol);
    QVERIFY(qAbs(x[2] - 2.0) < tol);
}

void TestMatrixSolver::errorIsRelativeToRightHandSide_data()
{
    QTest::addColumn<int>("type");

    QTest::newRow("CG") << int(RMatrixSolverConf::CG);
    QTest::newRow("GMRES") << int(RMatrixSolverConf::GMRES);
}

//! ||A||*||x|| of a long bar is larger than ||b|| by five orders. An error relative
//! to it would be reached with a solution which is still wrong.
void TestMatrixSolver::errorIsRelativeToRightHandSide()
{
    QFETCH(int,type);

    const uint n = 400;
    const RSparseMatrix a = makeBar(n,true);
    RRVector b(n,0.0);
    for (uint i=0;i<n;i++)
    {
        b[i] = 1.0 + double(i%7);
    }

    RMatrixSolverConf conf{RMatrixSolverConf::Type(type)};
    conf.setNInnerIterations(n);
    conf.setNOuterIterations(2000);
    conf.setSolverCvgValue(1.0e-8);
    conf.setOutputFrequency(0);

    RRVector x;
    RMatrixSolver solver(conf);
    solver.solve(a,b,x);

    const double error = findRelativeResidual(a,b,x);
    QVERIFY2(error < 1.1e-8,qPrintable(QString::number(error)));
}

//! Force at the end of a bar travels one node per iteration and its residual stays
//! the same until it reaches the fixed end.
void TestMatrixSolver::constantResidualIsNotConvergence()
{
    const uint n = 30;
    RRVector b(n,0.0);
    b[n-1] = 1.0;

    RRVector x;
    RMatrixSolver solver(makeCgConf());
    solver.solve(makeBar(n,true),b,x);

    for (uint i=0;i<n;i++)
    {
        QVERIFY2(qAbs(x[i] - double(i+1)) < tol,qPrintable(QString("%1: %2").arg(i).arg(x[i])));
    }
}

//! Weak material must not need more iterations than a strong one.
void TestMatrixSolver::smallMatrixValuesConverge()
{
    const uint n = 100;
    RRVector b(n,0.0);
    for (uint i=0;i<n;i++)
    {
        b[i] = 1.0 + double(i%7);
    }

    RMatrixSolverConf conf(makeCgConf());
    conf.setNOuterIterations(2*n);
    conf.setSolverCvgValue(1.0e-11);

    for (double scale : {1.0,1.0e-12,1.0e12})
    {
        const RSparseMatrix a = makeBar(n,true,scale);

        RRVector x;
        RMatrixSolver solver(conf);
        solver.solve(a,b,x);

        const double error = findRelativeResidual(a,b,x);
        QVERIFY2(error < 1.0e-10,qPrintable(QString("%1: %2").arg(scale).arg(error)));
    }
}

//! Nothing drives a free bar, so it stays where it was.
void TestMatrixSolver::zeroRightHandSideKeepsSolution()
{
    const uint n = 10;
    for (RMatrixSolverConf::Type type : {RMatrixSolverConf::CG,RMatrixSolverConf::GMRES})
    {
        RMatrixSolverConf conf(type);
        conf.setOutputFrequency(0);
        const RRVector b(n,0.0);
        RRVector x(n,300.0);
        RMatrixSolver solver(conf);
        solver.solve(makeBar(n,false),b,x);

        for (uint i=0;i<n;i++)
        {
            QVERIFY2(qAbs(x[i] - 300.0) < tol,qPrintable(QString("%1: %2").arg(i).arg(x[i])));
        }
    }
}

void TestMatrixSolver::iterationLimitIsReported_data()
{
    this->errorIsRelativeToRightHandSide_data();
}

void TestMatrixSolver::iterationLimitIsReported()
{
    QFETCH(int,type);

    const uint n = 50;
    const RSparseMatrix a = makeBar(n,true);
    RRVector b(n,0.0);
    b[n-1] = 1.0;

    RMatrixSolverConf conf{RMatrixSolverConf::Type(type)};
    conf.setNInnerIterations(10);
    conf.setNOuterIterations(2);
    conf.setOutputFrequency(0);

    RRVector x;
    QStringList warnings = solveWithWarnings(conf,a,b,x);
    QCOMPARE(warnings.size(),1);
    QVERIFY2(warnings[0].contains("above its convergence value"),qPrintable(warnings[0]));

    // Enough iterations. The only outer iteration of GMRES does not check its own result.
    conf.setNInnerIterations(n);
    conf.setNOuterIterations((type == int(RMatrixSolverConf::CG)) ? 2*n : 1);
    conf.setSolverCvgValue(1.0e-3);

    RRVector y;
    warnings = solveWithWarnings(conf,a,b,y);
    QVERIFY2(warnings.isEmpty(),qPrintable(warnings.join(' ')));

    // Nothing drives the bar and nothing has to be solved.
    b.fill(0.0);
    RRVector z;
    warnings = solveWithWarnings(conf,a,b,z);
    QVERIFY2(warnings.isEmpty(),qPrintable(warnings.join(' ')));
}

//! Information passes one spring per iteration, and everything is lost in a restart. Ten inner
//! iterations, the former default, can not solve the bar.
void TestMatrixSolver::defaultGmresSolvesLongBar()
{
    const uint n = 150;
    const RSparseMatrix a = makeBar(n,true);
    RRVector b(n,0.0);
    b[n-1] = 1.0;

    RMatrixSolverConf conf(RMatrixSolverConf::GMRES);
    QCOMPARE(conf.getNInnerIterations(),200u);
    conf.setOutputFrequency(0);

    RRVector x;
    QStringList warnings = solveWithWarnings(conf,a,b,x);
    QVERIFY2(warnings.isEmpty(),qPrintable(warnings.join(' ')));
    for (uint i=0;i<n;i++)
    {
        QVERIFY2(std::fabs(x[i] - double(i+1)) < 1.0e-5,qPrintable(QString("x[%1] = %2").arg(i).arg(x[i])));
    }

    conf.setNInnerIterations(10);
    RRVector y;
    warnings = solveWithWarnings(conf,a,b,y);
    QCOMPARE(warnings.size(),1);
}

void TestMatrixSolver::innerIterationsFitIntoMemory()
{
    const double GB = 1024.0*1024.0*1024.0;

    // 200 iterations of a million unknowns take 3.2e9 bytes.
    QCOMPARE(RMatrixSolver::findNInnerIterations(200,1000000,4.0*GB),200u);
    QCOMPARE(RMatrixSolver::findNInnerIterations(200,1000000,1.6e9),100u);
    // Never below the former default, and a lower number is kept.
    QCOMPARE(RMatrixSolver::findNInnerIterations(200,100000000,1.0*GB),10u);
    QCOMPARE(RMatrixSolver::findNInnerIterations(5,100000000,1.0*GB),5u);
    // Unknown size of memory.
    QCOMPARE(RMatrixSolver::findNInnerIterations(200,100000000,0.0),200u);
    QCOMPARE(RMatrixSolver::findNInnerIterations(200,0,1.0*GB),200u);
}

QTEST_APPLESS_MAIN(TestMatrixSolver)

#include "tst_matrix_solver.moc"
