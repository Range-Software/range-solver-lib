#include <QTest>

#include <cmath>

#include "rsolverfluid.h"
#include "turbulent_flow_models.h"

using namespace TurbulentFlowModels;

class TestSolverFluidLaminar : public QObject
{
    Q_OBJECT

private slots:

    void pressureStabilization_data();
    void pressureStabilization();
    void steadyChannelConverges_data();
    void steadyChannelConverges();
    void transientChannelConverges_data();
    void transientChannelConverges();
    void fluidsAtRestStayAtRest_data();
    void fluidsAtRestStayAtRest();
};

static uint nPasses = 0;

static void countPasses(const RMessage &message)
{
    if (message.contains("Convergence-V:"))
    {
        nPasses++;
    }
}

//! Run the solver and count passes of the flow solver.
static bool runAndCountPasses(RModel &model, QString &errorMessage)
{
    const RLogHandler logHandler = RLogger::getInstance().getLogHandler();
    RLogger::getInstance().flush();
    nPasses = 0;
    RLogger::getInstance().setLogHandler(countPasses);
    const bool success = runSolver(model,errorMessage);
    RLogger::getInstance().flush();
    RLogger::getInstance().setLogHandler(logHandler);
    return success;
}

void TestSolverFluidLaminar::pressureStabilization_data()
{
    QTest::addColumn<double>("density");
    QTest::addColumn<double>("viscosity");
    QTest::addColumn<double>("velocity");
    QTest::addColumn<double>("timeStepSize");
    QTest::addColumn<double>("expected");

    // Element size is 0.1
    QTest::newRow("inertia") << 1000.0 << 0.001 << 2.0 << 0.0 << 0.1/(2.0*2.0);
    QTest::newRow("viscosity") << 1.0 << 10.0 << 2.0 << 0.0 << 1.0*0.01/(12.0*10.0);
    QTest::newRow("at rest") << 1.0 << 10.0 << 0.0 << 0.0 << 1.0*0.01/(12.0*10.0);
    QTest::newRow("at rest, short time step") << 1000.0 << 0.001 << 0.0 << 0.002 << 0.001;
    QTest::newRow("inertia, long time step") << 1000.0 << 0.001 << 2.0 << 1.0e6 << 0.1/(2.0*2.0);
}

void TestSolverFluidLaminar::pressureStabilization()
{
    QFETCH(double,density);
    QFETCH(double,viscosity);
    QFETCH(double,velocity);
    QFETCH(double,timeStepSize);
    QFETCH(double,expected);

    const double tau = RSolverFluid::findPressureStabilization(density,viscosity,velocity,0.1,timeStepSize);
    QVERIFY2(std::fabs(tau - expected) < 1.0e-6*expected,qPrintable(QString("%1, expected %2").arg(tau).arg(expected)));
}

void TestSolverFluidLaminar::steadyChannelConverges_data()
{
    QTest::addColumn<double>("reynoldsNumber");
    QTest::addColumn<bool>("developed");

    QTest::newRow("Re 1") << 1.0 << true;
    QTest::newRow("Re 30") << 30.0 << true;
    QTest::newRow("Re 300") << 300.0 << false;
    QTest::newRow("Re 2000") << 2000.0 << false;
}

//! The matrix is close to the derivative of the residual, so only few passes are
//! needed. With inertia the iteration must not diverge from a fluid at rest.
void TestSolverFluidLaminar::steadyChannelConverges()
{
    QFETCH(double,reynoldsNumber);
    QFETCH(bool,developed);

    const uint maxPasses = 25;
    const Channel c{30,10,10.0,1.0};
    const double mu = density*c.speed*height/reynoldsNumber;
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,maxPasses,mu);

    QString errorMessage;
    QVERIFY2(runAndCountPasses(model,errorMessage),qPrintable(errorMessage));
    QVERIFY2(nPasses > 1 && nPasses < maxPasses,qPrintable(QString("%1 passes").arg(nPasses)));

    if (developed)
    {
        // Plane Poiseuille flow
        const double expected = 3.0*mu*c.speed/(height*height);
        const double computed = pressureGradient(model,c);
        QVERIFY2(std::fabs(computed - expected) < 0.1*expected,qPrintable(QString("dp/dx %1, expected %2").arg(computed).arg(expected)));
    }
}

void TestSolverFluidLaminar::transientChannelConverges_data()
{
    QTest::addColumn<double>("reynoldsNumber");
    QTest::addColumn<double>("timeStepSize");
    QTest::addColumn<int>("approximation");

    QTest::newRow("short steps") << 300.0 << 0.01 << int(R_TIME_MARCH_BACKWARD);
    QTest::newRow("long steps") << 300.0 << 0.5 << int(R_TIME_MARCH_BACKWARD);
    QTest::newRow("viscous") << 1.0 << 0.5 << int(R_TIME_MARCH_BACKWARD);
    QTest::newRow("long steps, central difference") << 300.0 << 0.5 << int(R_TIME_MARCH_CENTRAL);
    QTest::newRow("viscous, central difference") << 1.0 << 0.5 << int(R_TIME_MARCH_CENTRAL);
}

//! Every time step converges before it runs out of passes.
void TestSolverFluidLaminar::transientChannelConverges()
{
    QFETCH(double,reynoldsNumber);
    QFETCH(double,timeStepSize);
    QFETCH(int,approximation);

    const uint maxPasses = 15;
    const uint nTimeSteps = 3;
    const Channel c{20,6,5.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,maxPasses,density*c.speed*height/reynoldsNumber);
    setUpTimeSolver(model,nTimeSteps,timeStepSize);
    model.getTimeSolver().setTimeMarchApproximation(RTimeMarchApproximation(approximation));

    QString errorMessage;
    QVERIFY2(runAndCountPasses(model,errorMessage),qPrintable(errorMessage));
    QVERIFY2(nPasses > nTimeSteps && nPasses < 10*nTimeSteps,qPrintable(QString("%1 passes").arg(nPasses)));
}

void TestSolverFluidLaminar::fluidsAtRestStayAtRest_data()
{
    QTest::addColumn<double>("upperDensity");
    QTest::addColumn<double>("upperViscosity");
    QTest::addColumn<double>("timeStepSize");

    QTest::newRow("one fluid") << 1000.0 << 1.0e-3 << 0.01;
    QTest::newRow("water and oil") << 800.0 << 0.1 << 0.01;
    QTest::newRow("water and air") << 1.2 << 1.8e-5 << 0.01;
    QTest::newRow("water and air, long steps") << 1.2 << 1.8e-5 << 0.1;
    QTest::newRow("water and air, steady") << 1.2 << 1.8e-5 << 0.0;
}

//! Tank open at the top, heavy fluid in the lower third. Hydrostatic pressure is linear
//! in each of the fluids, so the elements hold it exactly.
void TestSolverFluidLaminar::fluidsAtRestStayAtRest()
{
    QFETCH(double,upperDensity);
    QFETCH(double,upperViscosity);
    QFETCH(double,timeStepSize);

    const double lowerDensity = 1000.0;
    const double g = 9.81;
    const uint n = 6;
    const uint nLower = 2;
    auto node = [](uint i, uint j, uint k) { return i + (n+1)*(j + (n+1)*k); };

    RModel model;
    model.setNNodes((n+1)*(n+1)*2);
    for (uint k=0;k<2;k++)
    {
        for (uint j=0;j<=n;j++)
        {
            for (uint i=0;i<=n;i++)
            {
                model.getNode(node(i,j,k)).set(double(i)/double(n),double(j)/double(n),double(k)/double(n));
            }
        }
    }
    for (uint j=0;j<n;j++)
    {
        for (uint i=0;i<n;i++)
        {
            addHexahedron(model,{ node(i,j,0),node(i+1,j,0),node(i+1,j+1,0),node(i,j+1,0),
                                  node(i,j,1),node(i+1,j,1),node(i+1,j+1,1),node(i,j+1,1) },(j < nLower) ? 0 : 1);
        }
    }
    // Opening, walls, sides
    for (uint i=0;i<n;i++)
    {
        addQuad(model,0,node(i,n,0),node(i,n,1),node(i+1,n,1),node(i+1,n,0));
        addQuad(model,1,node(i,0,0),node(i+1,0,0),node(i+1,0,1),node(i,0,1));
        addQuad(model,1,node(0,i,0),node(0,i,1),node(0,i+1,1),node(0,i+1,0));
        addQuad(model,1,node(n,i,0),node(n,i+1,0),node(n,i+1,1),node(n,i,1));
        for (uint j=0;j<n;j++)
        {
            addQuad(model,2,node(i,j,0),node(i,j+1,0),node(i+1,j+1,0),node(i+1,j,0));
            addQuad(model,2,node(i,j,1),node(i,j+1,1),node(i+1,j+1,1),node(i+1,j,1));
        }
    }

    const double densities[2] = { lowerDensity, upperDensity };
    const double viscosities[2] = { 1.0e-3, upperViscosity };
    for (uint i=0;i<2;i++)
    {
        RMaterial material(RMaterial::Liquid);
        RMaterialProperty densityProperty(RMaterialProperty::Density);
        densityProperty.add(293.15,densities[i]);
        material.add(densityProperty);
        RMaterialProperty viscosityProperty(RMaterialProperty::DynamicViscosity);
        viscosityProperty.add(293.15,viscosities[i]);
        material.add(viscosityProperty);
        model.getVolume(i).setMaterial(material);

        REnvironmentCondition gravity(R_ENVIRONMENT_CONDITION_G_ACCELERATION);
        for (uint j=0;j<gravity.size();j++)
        {
            RConditionComponent &component = gravity.getComponent(j);
            while (component.size() > 0)
            {
                component.remove(uint(0));
            }
            component.add(0.0,(component.getType() == R_VARIABLE_G_ACCELERATION_Y) ? -g : 0.0);
        }
        model.getVolume(i).addEnvironmentCondition(gravity);
    }

    RBoundaryCondition opening(R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    opening.getComponent(opening.findComponentPosition(R_VARIABLE_PRESSURE)).add(0.0,0.0);
    model.getSurface(0).addBoundaryCondition(opening);
    model.getSurface(1).addBoundaryCondition(RBoundaryCondition(R_BOUNDARY_CONDITION_WALL));
    model.getSurface(2).addBoundaryCondition(RBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS));

    RProblemTaskItem taskTree;
    taskTree.setNIterations(10);
    taskTree.setCvgValue(1.0e-6);
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID));
    model.setProblemTaskTree(taskTree);
    model.getMatrixSolverConf(RMatrixSolverConf::GMRES).setOutputFrequency(0);
    model.getMatrixSolverConf(RMatrixSolverConf::GMRES).setNInnerIterations(200);
    if (timeStepSize > 0.0)
    {
        setUpTimeSolver(model,3,timeStepSize);
    }

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));

    const double interface = double(nLower)/double(n);
    const double bottomPressure = g*(upperDensity*(1.0 - interface) + lowerDensity*interface);
    for (uint i=0;i<model.getNNodes();i++)
    {
        const double y = position(model,i)[1];
        const double expected = g*(upperDensity*(1.0 - std::max(y,interface)) + lowerDensity*std::max(interface - y,0.0));
        const double computed = value(model,R_VARIABLE_PRESSURE,i);
        QVERIFY2(std::fabs(computed - expected) < 1.0e-4*bottomPressure,
                 qPrintable(QString("node %1: pressure %2, expected %3").arg(i).arg(computed).arg(expected)));
        for (uint j=0;j<3;j++)
        {
            const double speed = std::fabs(value(model,R_VARIABLE_VELOCITY,i,j));
            QVERIFY2(speed < 1.0e-4,qPrintable(QString("node %1: speed %2").arg(i).arg(speed)));
        }
    }
}

QTEST_APPLESS_MAIN(TestSolverFluidLaminar)

#include "tst_solver_fluid_laminar.moc"
