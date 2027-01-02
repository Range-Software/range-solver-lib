#include <QTest>

#include <cmath>
#include <functional>

#include "rsolverfluid.h"
#include "turbulent_flow_models.h"

using namespace TurbulentFlowModels;

class TestSolverFluidInterface : public QObject
{
    Q_OBJECT

private slots:

    void cleanup();

    void wrongSetupIsRejected_data();
    void wrongSetupIsRejected();
    void coupledProblemIsRejected_data();
    void coupledProblemIsRejected();
    void layersStayAtRest_data();
    void layersStayAtRest();
    void oneFluidStaysAtRestAtOpening();
    void longTimeStepIsReported_data();
    void longTimeStepIsReported();
    void enteringFluidFillsTank();
    void interfaceSlidesOnWalls_data();
    void interfaceSlidesOnWalls();
    void chosenFluidEnters_data();
    void chosenFluidEnters();
    void layeredChannel_data();
    void layeredChannel();
    void restartContinues();
    void damBreak_data();
    void damBreak();
};

struct Fluid
{
    double density;
    double viscosity;
};

static const Fluid water = { 1000.0, 1.0e-3 };
static const Fluid air = { 1.2, 1.8e-5 };

static const double gravity = 9.81;

enum Side
{
    Left = 0,
    Right,
    Bottom,
    Top,
    Sides
};

//! Slice of a tank which is one element thick. Axis y points up.
struct Tank
{
    uint nx;
    uint ny;
    double h;

    uint node(uint i, uint j, uint k = 0) const
    {
        return i + (this->nx+1)*(j + (this->ny+1)*k);
    }
};

static void setGravity(RElementGroup &elementGroup, double g)
{
    REnvironmentCondition condition(R_ENVIRONMENT_CONDITION_G_ACCELERATION);
    for (uint i=0;i<condition.size();i++)
    {
        RConditionComponent &component = condition.getComponent(i);
        while (component.size() > 0)
        {
            component.remove(uint(0));
        }
        component.add(0.0,(component.getType() == R_VARIABLE_G_ACCELERATION_Y) ? -g : 0.0);
    }
    elementGroup.addEnvironmentCondition(condition);
}

static void setFluid(RVolume &volume, const Fluid &fluid)
{
    RMaterial material(RMaterial::Liquid);
    RMaterialProperty density(RMaterialProperty::Density);
    density.add(293.15,fluid.density);
    material.add(density);
    RMaterialProperty viscosity(RMaterialProperty::DynamicViscosity);
    viscosity.add(293.15,fluid.viscosity);
    material.add(viscosity);
    volume.setMaterial(material);
}

//! Build a tank in which function findFluid gives position of the fluid at a point.
static RModel buildTank(const Tank &tank, const std::vector<Fluid> &fluids, const std::function<uint(double,double)> &findFluid, double g)
{
    RModel model;
    model.setNNodes((tank.nx+1)*(tank.ny+1)*2);
    for (uint k=0;k<2;k++)
    {
        for (uint j=0;j<=tank.ny;j++)
        {
            for (uint i=0;i<=tank.nx;i++)
            {
                model.getNode(tank.node(i,j,k)).set(i*tank.h,j*tank.h,k*tank.h);
            }
        }
    }
    for (uint j=0;j<tank.ny;j++)
    {
        for (uint i=0;i<tank.nx;i++)
        {
            addHexahedron(model,{ tank.node(i,j,0), tank.node(i+1,j,0), tank.node(i+1,j+1,0), tank.node(i,j+1,0),
                                  tank.node(i,j,1), tank.node(i+1,j,1), tank.node(i+1,j+1,1), tank.node(i,j+1,1) },
                          findFluid((i+0.5)*tank.h,(j+0.5)*tank.h));
        }
    }
    for (uint j=0;j<tank.ny;j++)
    {
        addQuad(model,Left,tank.node(0,j,0),tank.node(0,j,1),tank.node(0,j+1,1),tank.node(0,j+1,0));
        addQuad(model,Right,tank.node(tank.nx,j,0),tank.node(tank.nx,j+1,0),tank.node(tank.nx,j+1,1),tank.node(tank.nx,j,1));
    }
    for (uint i=0;i<tank.nx;i++)
    {
        addQuad(model,Bottom,tank.node(i,0,0),tank.node(i+1,0,0),tank.node(i+1,0,1),tank.node(i,0,1));
        addQuad(model,Top,tank.node(i,tank.ny,0),tank.node(i,tank.ny,1),tank.node(i+1,tank.ny,1),tank.node(i+1,tank.ny,0));
    }
    for (uint j=0;j<tank.ny;j++)
    {
        for (uint i=0;i<tank.nx;i++)
        {
            addQuad(model,Sides,tank.node(i,j,0),tank.node(i,j+1,0),tank.node(i+1,j+1,0),tank.node(i+1,j,0));
            addQuad(model,Sides,tank.node(i,j,1),tank.node(i+1,j,1),tank.node(i+1,j+1,1),tank.node(i,j+1,1));
        }
    }

    for (uint i=0;i<model.getNVolumes();i++)
    {
        setFluid(model.getVolume(i),fluids[i]);
        setGravity(model.getVolume(i),g);
    }
    for (uint i=0;i<model.getNSurfaces();i++)
    {
        // Used only when interface is not tracked.
        model.getSurface(i).setMaterial(model.getVolume(0).getMaterial());
        setGravity(model.getSurface(i),g);
    }

    RProblemTaskItem taskTree;
    taskTree.setNIterations(20);
    taskTree.setCvgValue(1.0e-4);
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID));
    model.setProblemTaskTree(taskTree);
    model.getMatrixSolverConf(RMatrixSolverConf::GMRES).setOutputFrequency(0);
    model.getMatrixSolverConf(RMatrixSolverConf::GMRES).setNInnerIterations(200);
    return model;
}

static void setBoundary(RModel &model, Side side, RBoundaryConditionType type, double value = 0.0)
{
    RBoundaryCondition condition(type);
    for (RVariableType variableType : { R_VARIABLE_PRESSURE, R_VARIABLE_VELOCITY })
    {
        const uint position = condition.findComponentPosition(variableType);
        if (position != RConstants::eod)
        {
            condition.getComponent(position).add(0.0,value);
        }
    }
    model.getSurface(side).addBoundaryCondition(condition);
}

static double findSpeed(const RModel &model)
{
    double speed = 0.0;
    for (uint i=0;i<model.getNNodes();i++)
    {
        speed = std::max(speed,std::hypot(value(model,R_VARIABLE_VELOCITY,i,0),
                                          value(model,R_VARIABLE_VELOCITY,i,1),
                                          value(model,R_VARIABLE_VELOCITY,i,2)));
    }
    return speed;
}

//! Volume of the first fluid after each time step and number of warnings about the step.
static std::vector<double> volumes;
static uint nStepWarnings = 0;
static std::function<void()> stepFinished;

static void readLog(const RMessage &message)
{
    if (message.contains("Denser fluid:"))
    {
        volumes.push_back(message.section(':',1).section('[',0,0).trimmed().toDouble());
        if (stepFinished)
        {
            stepFinished();
        }
    }
    if (message.contains("Time step is too long"))
    {
        nStepWarnings++;
    }
}

static bool runAndReadLog(RModel &model, QString &errorMessage)
{
    const RLogHandler logHandler = RLogger::getInstance().getLogHandler();
    RLogger::getInstance().flush();
    volumes.clear();
    nStepWarnings = 0;
    RLogger::getInstance().setLogHandler(readLog);
    const bool success = runSolver(model,errorMessage);
    RLogger::getInstance().flush();
    RLogger::getInstance().setLogHandler(logHandler);
    return success;
}

//! Two layers of the same thickness in a square tank with frictionless walls.
static RModel buildLayers(uint n, const Fluid &lower, const Fluid &upper)
{
    const Tank tank = { n, n, 1.0/n };
    RModel model = buildTank(tank,{ lower, upper },[](double, double y) { return y < 0.5 ? 0u : 1u; },gravity);
    for (Side side : { Left, Bottom, Sides })
    {
        setBoundary(model,side,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    }
    return model;
}

void TestSolverFluidInterface::cleanup()
{
    stepFinished = nullptr;
}

void TestSolverFluidInterface::wrongSetupIsRejected_data()
{
    QTest::addColumn<int>("nFluids");
    QTest::addColumn<bool>("transient");
    QTest::addColumn<bool>("turbulent");
    QTest::addColumn<QString>("expected");

    QTest::newRow("one fluid") << 1 << true << false << "volumes of the model have 1";
    QTest::newRow("three fluids") << 3 << true << false << "volumes of the model have 3";
    QTest::newRow("steady state") << 2 << false << false << "transient";
    QTest::newRow("turbulence") << 2 << true << true << "turbulent";
}

void TestSolverFluidInterface::wrongSetupIsRejected()
{
    QFETCH(int,nFluids);
    QFETCH(bool,transient);
    QFETCH(bool,turbulent);
    QFETCH(QString,expected);

    const std::vector<Fluid> fluids = { water, (nFluids > 1) ? air : water, { 800.0, 0.1 } };
    const Tank tank = { 3, 3, 1.0 };
    RModel model = buildTank(tank,fluids,[nFluids](double, double y) { return std::min(uint(y),uint(std::max(nFluids,2)-1)); },gravity);
    for (Side side : { Left, Right, Bottom, Sides })
    {
        setBoundary(model,side,R_BOUNDARY_CONDITION_WALL);
    }
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    if (transient)
    {
        setUpTimeSolver(model,1,0.01);
    }
    if (turbulent)
    {
        model.getProblemSetup().getFluidSetup().setTurbulenceModel(R_TURBULENCE_MODEL_K_EPSILON);
    }

    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    QString errorMessage;
    QVERIFY(!runSolver(model,errorMessage));
    QVERIFY2(errorMessage.contains(expected),errorMessage.toUtf8().constData());
}

void TestSolverFluidInterface::coupledProblemIsRejected_data()
{
    QTest::addColumn<int>("problemType");

    QTest::newRow("heat") << int(R_PROBLEM_FLUID_HEAT);
    QTest::newRow("contaminant") << int(R_PROBLEM_FLUID_PARTICLE);
}

//! Heat and contaminants would be computed with materials of volumes, not of the fluids which moved there.
void TestSolverFluidInterface::coupledProblemIsRejected()
{
    QFETCH(int,problemType);

    const Tank tank = { 2, 2, 1.0 };
    RModel model = buildTank(tank,{ water, air },[](double, double y) { return uint(y); },gravity);
    setUpTimeSolver(model,1,0.01);
    RProblemTaskItem taskTree = model.getProblemTaskTree();
    taskTree.addChild(RProblemTaskItem(RProblemType(problemType)));
    model.setProblemTaskTree(taskTree);
    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);

    // Results which the model already has are not lost.
    RVariable variable(R_VARIABLE_PRESSURE);
    model.addVariable(variable);

    QString errorMessage;
    QVERIFY(!runSolver(model,errorMessage));
    QVERIFY2(errorMessage.contains(RProblem::getName(RProblemType(problemType))) && errorMessage.contains("two fluids"),
             errorMessage.toUtf8().constData());
    QCOMPARE(model.getNVariables(),1u);
}

void TestSolverFluidInterface::layersStayAtRest_data()
{
    QTest::addColumn<double>("density");
    QTest::addColumn<double>("viscosity");
    QTest::addColumn<bool>("openSide");

    QTest::newRow("similar fluids") << 800.0 << 1.0e-3 << false;
    QTest::newRow("water and air") << air.density << air.viscosity << false;
    QTest::newRow("similar fluids, open side") << 800.0 << 1.0e-3 << true;
    QTest::newRow("water and air, open side") << air.density << air.viscosity << true;
}

void TestSolverFluidInterface::layersStayAtRest()
{
    QFETCH(double,density);
    QFETCH(double,viscosity);
    QFETCH(bool,openSide);

    const uint n = 8;
    RModel model = buildLayers(n,water,{ density, viscosity });
    setBoundary(model,Right,openSide ? R_BOUNDARY_CONDITION_PRESSURE_IMPLICIT : R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Top,openSide ? R_BOUNDARY_CONDITION_WALL_FRICTIONLESS : R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    setUpTimeSolver(model,5,0.01);

    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    // Free fall would reach 0.5 m/s in this time.
    QCOMPARE_LT(findSpeed(model),1.0e-8);
    const double pressure = 0.5 * gravity * (water.density + density);
    QCOMPARE_LT(std::abs(value(model,R_VARIABLE_PRESSURE,0) - pressure),1.0e-6*pressure);
    QCOMPARE(volumes.size(),size_t(5));
    QCOMPARE_LT(std::abs(volumes.back() - 0.5/n),1.0e-6/n);
}

void TestSolverFluidInterface::oneFluidStaysAtRestAtOpening()
{
    RModel model = buildLayers(8,water,water);
    setBoundary(model,Right,R_BOUNDARY_CONDITION_PRESSURE_IMPLICIT);
    setBoundary(model,Top,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setUpTimeSolver(model,5,0.1);

    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    QCOMPARE_LT(findSpeed(model),1.0e-8);
    QCOMPARE(model.findVariable(R_VARIABLE_VOF),RConstants::eod);
}

void TestSolverFluidInterface::longTimeStepIsReported_data()
{
    QTest::addColumn<double>("timeStepSize");
    QTest::addColumn<uint>("expected");

    QTest::newRow("short") << 0.01 << 0u;
    QTest::newRow("long") << 0.2 << 1u;
}

void TestSolverFluidInterface::longTimeStepIsReported()
{
    QFETCH(double,timeStepSize);
    QFETCH(uint,expected);

    RModel model = buildLayers(6,water,air);
    setBoundary(model,Right,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    setUpTimeSolver(model,3,timeStepSize);

    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    QCOMPARE(nStepWarnings,expected);
}

void TestSolverFluidInterface::enteringFluidFillsTank()
{
    const uint n = 8;
    const double speed = 0.5;
    RModel model = buildLayers(n,water,air);
    model.getSurface(Bottom).removeBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Bottom,R_BOUNDARY_CONDITION_INFLOW_VELOCITY,speed);
    setBoundary(model,Right,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    setUpTimeSolver(model,25,0.02);

    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    const double level = 0.5 + 25 * 0.02 * speed;
    QCOMPARE_LT(std::abs(volumes.back()*n - level),0.01);
    for (uint i=0;i<model.getNNodes();i++)
    {
        const double distance = position(model,i)[1] - level;
        if (std::abs(distance) > 2.0/n)
        {
            QCOMPARE_LT(std::abs(value(model,R_VARIABLE_VOF,i) - ((distance < 0.0) ? 100.0 : 0.0)),2.0);
        }
    }
}

void TestSolverFluidInterface::interfaceSlidesOnWalls_data()
{
    QTest::addColumn<int>("n");

    QTest::newRow("coarse") << 8;
    QTest::newRow("fine") << 16;
}

//! Level of water which fills a tank is the same on walls with friction as in the middle.
//! It used to stay at its first height on the walls.
void TestSolverFluidInterface::interfaceSlidesOnWalls()
{
    QFETCH(int,n);

    const double speed = 0.5;
    const uint nSteps = 30;
    const double dt = 0.02;
    const Tank tank = { uint(n), uint(n), 1.0/n };
    RModel model = buildLayers(tank.ny,water,air);
    model.getSurface(Bottom).removeBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Bottom,R_BOUNDARY_CONDITION_INFLOW_VELOCITY,speed);
    model.getSurface(Left).removeBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Left,R_BOUNDARY_CONDITION_WALL);
    setBoundary(model,Right,R_BOUNDARY_CONDITION_WALL);
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    setUpTimeSolver(model,nSteps,dt);

    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    // Edges of the inlet belong to the walls, nothing enters there.
    const double inflow = speed * (1.0 - tank.h);
    const double level = 0.5 + nSteps * dt * inflow;
    qInfo("mean level %g, expected %g",volumes.back()*n,level);
    QCOMPARE_LT(std::abs(volumes.back()*n - level),0.01);
    for (uint i=0;i<=tank.nx;i++)
    {
        double nodeLevel = 0.0;
        for (uint j=0;j<=tank.ny;j++)
        {
            const double weight = (j == 0 || j == tank.ny) ? 0.5 : 1.0;
            nodeLevel += 0.01 * weight * tank.h * value(model,R_VARIABLE_VOF,tank.node(i,j));
        }
        qInfo("x = %g: level %g",i*tank.h,nodeLevel);
        QCOMPARE_LT(std::abs(nodeLevel - level),tank.h);
        // No drops are left behind.
        QCOMPARE_GT(value(model,R_VARIABLE_VOF,tank.node(i,tank.ny/2)),98.0);
    }
    // Flow does not slide, only the interface does.
    QCOMPARE(value(model,R_VARIABLE_VELOCITY,tank.node(0,tank.ny/2),1),0.0);
}

void TestSolverFluidInterface::chosenFluidEnters_data()
{
    QTest::addColumn<double>("first");
    QTest::addColumn<double>("second");

    QTest::newRow("the other fluid") << 0.0 << 0.0;
    QTest::newRow("the same fluid") << 100.0 << 100.0;
    QTest::newRow("changed in time") << 0.0 << 100.0;
}

//! Fluids are carried by uniform flow without gravity. Water fills the lower half at first.
void TestSolverFluidInterface::chosenFluidEnters()
{
    QFETCH(double,first);
    QFETCH(double,second);

    const uint n = 16;
    const double speed = 0.5;
    const double dt = 0.02;
    const uint nSteps = 40;
    const Tank tank = { 2, n, 1.0/n };
    RModel model = buildTank(tank,{ water, air },[](double, double y) { return y < 0.5 ? 0u : 1u; },0.0);
    for (Side side : { Left, Right, Sides })
    {
        setBoundary(model,side,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    }
    setBoundary(model,Bottom,R_BOUNDARY_CONDITION_INFLOW_VELOCITY,speed);
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    setUpTimeSolver(model,nSteps,dt);

    RBoundaryCondition condition(R_BOUNDARY_CONDITION_VOLUME_FRACTION);
    RConditionComponent &component = condition.getComponent(condition.findComponentPosition(R_VARIABLE_VOF));
    component.add(0.0,first);
    component.add(0.5*nSteps*dt - 0.01*dt,first);
    component.add(0.5*nSteps*dt,second);
    model.getSurface(Bottom).addBoundaryCondition(condition);

    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    const double distance = nSteps * dt * speed;
    const auto isWater = [&](double y)
    {
        return (y < 0.5*distance) ? second > 50.0 : (y < distance) ? first > 50.0 : y < 0.5 + distance;
    };
    for (uint j=0;j<=n;j++)
    {
        const double y = j * tank.h;
        const double fraction = value(model,R_VARIABLE_VOF,tank.node(1,j));
        qInfo("y = %g: %g",y,fraction);
        // Fluid which enters is at nodes of the opening at once, a half of an element sooner.
        if (isWater(y - 2.5*tank.h) == isWater(y + 2.5*tank.h) && isWater(y) == isWater(y + 2.5*tank.h))
        {
            QCOMPARE_LT(std::abs(fraction - (isWater(y) ? 100.0 : 0.0)),5.0);
        }
    }
}

void TestSolverFluidInterface::layeredChannel_data()
{
    QTest::addColumn<double>("upperDensity");
    QTest::addColumn<double>("upperViscosity");

    QTest::newRow("viscosity 5:1") << 1.0 << 0.2;
    QTest::newRow("viscosity 5:1, density 10:1") << 0.1 << 0.2;
}

void TestSolverFluidInterface::layeredChannel()
{
    QFETCH(double,upperDensity);
    QFETCH(double,upperViscosity);

    // Height of the channel is 1 and length 3.
    const Fluid lower = { 1.0, 1.0 };
    const Fluid upper = { upperDensity, upperViscosity };
    const uint n = 12;
    const Tank tank = { 3*n, n, 1.0/n };
    RModel model = buildTank(tank,{ lower, upper },[](double, double y) { return y < 0.5 ? 0u : 1u; },0.0);
    setBoundary(model,Left,R_BOUNDARY_CONDITION_PRESSURE_IMPLICIT,3.0);
    setBoundary(model,Right,R_BOUNDARY_CONDITION_PRESSURE_IMPLICIT,0.0);
    setBoundary(model,Bottom,R_BOUNDARY_CONDITION_WALL);
    setBoundary(model,Top,R_BOUNDARY_CONDITION_WALL);
    setBoundary(model,Sides,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setUpTimeSolver(model,10,0.2);

    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    // Flow is not parallel at the ends, pressure gradient is taken from the middle.
    double gradient = 0.0;
    for (uint j=0;j<=n;j++)
    {
        gradient += (value(model,R_VARIABLE_PRESSURE,tank.node(n,j)) - value(model,R_VARIABLE_PRESSURE,tank.node(2*n,j))) / (n + 1);
    }

    // u = -y^2/(2 mu) + c y in the lower layer and the same from the upper wall in the
    // upper one, velocity and shear stress are equal on the interface.
    const double u1 = lower.viscosity;
    const double u2 = upper.viscosity;
    const double interfaceSpeed = 0.25 / (u1 + u2);
    double maxError = 0.0;
    double maxSpeed = 0.0;
    double flowRate = 0.0;
    double expectedFlowRate = 0.0;
    for (uint j=0;j<=n;j++)
    {
        const double y = double(j)/n;
        const double d = (y <= 0.5) ? y : 1.0 - y;
        const double u = (y <= 0.5) ? u1 : u2;
        const double expected = gradient * (d * (0.5 - d) / (2.0*u) + 2.0 * d * interfaceSpeed);
        maxSpeed = std::max(maxSpeed,expected);
        const double computed = value(model,R_VARIABLE_VELOCITY,tank.node(3*n/2,j),0);
        flowRate += computed / n;
        expectedFlowRate += expected / n;
        // Interface is spread over elements next to it, the exact one is sharp.
        if (std::abs(y - 0.5) > 1.5/n)
        {
            maxError = std::max(maxError,std::abs(computed - expected));
        }
    }
    qInfo("pressure gradient is %g",gradient);
    qInfo("largest error is %g of the largest velocity, flow rate %g times the exact one",maxError/maxSpeed,flowRate/expectedFlowRate);
    QCOMPARE_LT(maxError,0.05*maxSpeed);
    QCOMPARE_LT(std::abs(flowRate/expectedFlowRate - 1.0),0.05);
}

void TestSolverFluidInterface::restartContinues()
{
    // Column of water which falls down.
    const Tank tank = { 12, 8, 0.1 };
    const uint nSteps = 8;
    std::vector<RModel> models;
    for (uint i=0;i<2;i++)
    {
        models.push_back(buildTank(tank,{ water, air },[](double x, double y) { return (x < 0.4 && y < 0.6) ? 0u : 1u; },gravity));
        for (Side side : { Left, Right, Bottom, Sides })
        {
            setBoundary(models[i],side,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
        }
        models[i].getProblemSetup().getFluidSetup().setInterfaceTracking(true);
        setBoundary(models[i],Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    }

    QString errorMessage;
    setUpTimeSolver(models[0],nSteps,0.01);
    QVERIFY2(runAndReadLog(models[0],errorMessage),errorMessage.toUtf8().constData());

    setUpTimeSolver(models[1],nSteps/2,0.01);
    QVERIFY2(runAndReadLog(models[1],errorMessage),errorMessage.toUtf8().constData());
    models[1].getProblemSetup().setRestart(true);
    QVERIFY2(runAndReadLog(models[1],errorMessage),errorMessage.toUtf8().constData());
    QCOMPARE(volumes.size(),size_t(nSteps/2));

    double maxDifference = 0.0;
    double maxChange = 0.0;
    for (uint i=0;i<models[0].getNNodes();i++)
    {
        const RR3Vector p = position(models[0],i);
        const double start = (p[0] < 0.45 && p[1] < 0.65) ? 100.0 : 0.0;
        maxDifference = std::max(maxDifference,std::abs(value(models[0],R_VARIABLE_VOF,i) - value(models[1],R_VARIABLE_VOF,i)));
        maxChange = std::max(maxChange,std::abs(value(models[0],R_VARIABLE_VOF,i) - start));
    }
    qInfo("largest difference %g per cent",maxDifference);
    QCOMPARE_GT(maxChange,20.0);
    QCOMPARE_LT(maxDifference,2.0);
}

//! Interpolate time in which a quantity reaches given value.
static double findTime(const std::vector<double> &times, const std::vector<double> &values, double value)
{
    for (size_t i=1;i<times.size();i++)
    {
        if ((values[i-1] - value) * (values[i] - value) <= 0.0 && values[i] != values[i-1])
        {
            return times[i-1] + (times[i] - times[i-1]) * (value - values[i-1]) / (values[i] - values[i-1]);
        }
    }
    return -1.0;
}

void TestSolverFluidInterface::damBreak_data()
{
    QTest::addColumn<bool>("friction");
    QTest::addColumn<double>("topTolerance");

    QTest::newRow("frictionless walls") << false << 0.15;
    // Water next to the wall sinks sooner on a coarse mesh. At a half of the height it is
    // by 22 % with 4 elements, by 12 % with 8 and by 8 % with 12.
    QTest::newRow("walls with friction") << true << 0.3;
}

void TestSolverFluidInterface::damBreak()
{
    QFETCH(bool,friction);
    QFETCH(double,topTolerance);

    // J. C. Martin and W. J. Moyce, An experimental study of the collapse of liquid columns
    // on a rigid horizontal plane, 1952. Column is 2.25 in wide and twice as high.
    // Table 2: distance of the front Z = x/a, time T = t*sqrt(2g/a).
    const std::vector<std::array<double,2>> front = { { 1.44, 1.19 }, { 1.89, 1.63 }, { 2.33, 1.98 }, { 2.78, 2.32 }, { 3.22, 2.65 }, { 3.67, 2.97 } };
    // Table 6: height of the column H = y/(2a), time t*sqrt(g/a).
    const std::vector<std::array<double,2>> top = { { 0.89, 0.77 }, { 0.78, 1.08 }, { 0.67, 1.46 }, { 0.56, 1.84 }, { 0.50, 2.00 } };

    const double a = 0.05715;
    const uint n = 8;
    const Tank tank = { 5*n, 3*n, a/n };
    RModel model = buildTank(tank,{ water, air },[a](double x, double y) { return (x < a && y < 2.0*a) ? 0u : 1u; },gravity);
    for (Side side : { Left, Right, Bottom, Sides })
    {
        setBoundary(model,side,(friction && side != Sides) ? R_BOUNDARY_CONDITION_WALL : R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    }
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    const double dt = 0.004;
    setUpTimeSolver(model,40,dt);

    std::vector<double> times = { 0.0 };
    std::vector<double> distances = { 1.0 };
    std::vector<double> heights = { 1.0 };
    stepFinished = [&]()
    {
        // The last point with half of water along the floor and along the wall.
        const auto findEnd = [&model](const std::function<uint(uint)> &node, uint size)
        {
            double end = 0.0;
            for (uint i=1;i<=size;i++)
            {
                const double f0 = value(model,R_VARIABLE_VOF,node(i-1));
                const double f1 = value(model,R_VARIABLE_VOF,node(i));
                if (f0 >= 50.0 && f1 < 50.0)
                {
                    end = i - 1 + (f0 - 50.0) / (f0 - f1);
                }
            }
            return end;
        };
        times.push_back(times.size() * dt * std::sqrt(gravity/a));
        distances.push_back(findEnd([&tank](uint i) { return tank.node(i,0); },tank.nx) / n);
        heights.push_back(findEnd([&tank](uint i) { return tank.node(0,i); },tank.ny) / (2.0*n));
    };

    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    stepFinished = nullptr;
    QCOMPARE(times.size(),size_t(41));
    QCOMPARE(nStepWarnings,0u);

    // Measured times of the front were shifted to agree at the first of these points.
    const double shift = front[0][1] - std::sqrt(2.0) * findTime(times,distances,front[0][0]);
    qInfo("front: measured times are shifted by %g",shift);
    for (const auto &point : front)
    {
        const double time = std::sqrt(2.0) * findTime(times,distances,point[0]) + shift;
        qInfo("front %g: computed time %g, measured %g",point[0],time,point[1]);
        QCOMPARE_LT(std::abs(time - point[1]),0.1*point[1]);
    }
    QCOMPARE_LT(std::abs(shift),0.4);
    for (const auto &point : top)
    {
        const double time = findTime(times,heights,point[0]);
        qInfo("top %g: computed time %g, measured %g",point[0],time,point[1]);
        QCOMPARE_LT(std::abs(time - point[1]),topTolerance*point[1]);
    }

    const double volume = 2.0*a*a*tank.h;
    qInfo("volume of water changed by %g",volumes.back()/volume - 1.0);
    QCOMPARE_LT(std::abs(volumes.back() - volume),0.001*volume);
}

QTEST_MAIN(TestSolverFluidInterface)

#include "tst_solver_fluid_interface.moc"
