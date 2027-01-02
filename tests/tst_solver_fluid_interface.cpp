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
    void flatInterfaceDoesNotPull_data();
    void flatInterfaceDoesNotPull();
    void dropAtRest_data();
    void dropAtRest();
    void dropOscillates();
    void dropOnWall_data();
    void dropOnWall();
    void roundDropAtRest();
    void roundDropOscillates();
    void roundDropOnWall_data();
    void roundDropOnWall();
    void wavesOnInterface_data();
    void wavesOnInterface();
    void smallDropSinks();
    void wrongContactAngleIsRefused();
    void restartContinues();
    void damBreak_data();
    void damBreak();
    void wrongHeatPropertiesAreRejected_data();
    void wrongHeatPropertiesAreRejected();
    void heatIsConductedThroughBothFluids();
    void temperatureOfTouchingFluids();
    void heatMovesWithFluid();
    void fluidKeepsItsHeat_data();
    void fluidKeepsItsHeat();
    void propertiesFollowTemperature();
    void restartContinuesWithHeat();
    void solidHeatsFluidsAtRest_data();
    void solidHeatsFluidsAtRest();
    void heatOfSolidAndFluidsIsKept_data();
    void heatOfSolidAndFluidsIsKept();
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

//! Slice of a tank which is one element thick, unless it has more layers. Axis y points up.
struct Tank
{
    uint nx;
    uint ny;
    double h;
    uint nz = 1;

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
static RModel buildTank(const Tank &tank, const std::vector<Fluid> &fluids, const std::function<uint(double,double,double)> &findFluid, double g)
{
    RModel model;
    model.setNNodes((tank.nx+1)*(tank.ny+1)*(tank.nz+1));
    for (uint k=0;k<=tank.nz;k++)
    {
        for (uint j=0;j<=tank.ny;j++)
        {
            for (uint i=0;i<=tank.nx;i++)
            {
                model.getNode(tank.node(i,j,k)).set(i*tank.h,j*tank.h,k*tank.h);
            }
        }
    }
    for (uint k=0;k<tank.nz;k++)
    {
        for (uint j=0;j<tank.ny;j++)
        {
            for (uint i=0;i<tank.nx;i++)
            {
                addHexahedron(model,{ tank.node(i,j,k), tank.node(i+1,j,k), tank.node(i+1,j+1,k), tank.node(i,j+1,k),
                                      tank.node(i,j,k+1), tank.node(i+1,j,k+1), tank.node(i+1,j+1,k+1), tank.node(i,j+1,k+1) },
                              findFluid((i+0.5)*tank.h,(j+0.5)*tank.h,(k+0.5)*tank.h));
            }
        }
        for (uint j=0;j<tank.ny;j++)
        {
            addQuad(model,Left,tank.node(0,j,k),tank.node(0,j,k+1),tank.node(0,j+1,k+1),tank.node(0,j+1,k));
            addQuad(model,Right,tank.node(tank.nx,j,k),tank.node(tank.nx,j+1,k),tank.node(tank.nx,j+1,k+1),tank.node(tank.nx,j,k+1));
        }
        for (uint i=0;i<tank.nx;i++)
        {
            addQuad(model,Bottom,tank.node(i,0,k),tank.node(i+1,0,k),tank.node(i+1,0,k+1),tank.node(i,0,k+1));
            addQuad(model,Top,tank.node(i,tank.ny,k),tank.node(i,tank.ny,k+1),tank.node(i+1,tank.ny,k+1),tank.node(i+1,tank.ny,k));
        }
    }
    for (uint j=0;j<tank.ny;j++)
    {
        for (uint i=0;i<tank.nx;i++)
        {
            addQuad(model,Sides,tank.node(i,j,0),tank.node(i,j+1,0),tank.node(i+1,j+1,0),tank.node(i+1,j,0));
            addQuad(model,Sides,tank.node(i,j,tank.nz),tank.node(i+1,j,tank.nz),tank.node(i+1,j+1,tank.nz),tank.node(i,j+1,tank.nz));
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

static RModel buildTank(const Tank &tank, const std::vector<Fluid> &fluids, const std::function<uint(double,double)> &findFluid, double g)
{
    return buildTank(tank,fluids,[&findFluid](double x, double y, double) { return findFluid(x,y); },g);
}

static void setBoundary(RModel &model, Side side, RBoundaryConditionType type, double value = 0.0)
{
    RBoundaryCondition condition(type);
    for (RVariableType variableType : { R_VARIABLE_PRESSURE, R_VARIABLE_VELOCITY, R_VARIABLE_CONTACT_ANGLE })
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

//! Contaminants would be computed with materials of volumes, not of the fluids which moved there.
void TestSolverFluidInterface::coupledProblemIsRejected()
{
    const RProblemType problemType = R_PROBLEM_FLUID_PARTICLE;
    const Tank tank = { 2, 2, 1.0 };
    RModel model = buildTank(tank,{ water, air },[](double, double y) { return uint(y); },gravity);
    setUpTimeSolver(model,1,0.01);
    RProblemTaskItem taskTree = model.getProblemTaskTree();
    taskTree.addChild(RProblemTaskItem(problemType));
    model.setProblemTaskTree(taskTree);
    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);

    // Results which the model already has are not lost.
    RVariable variable(R_VARIABLE_PRESSURE);
    model.addVariable(variable);

    QString errorMessage;
    QVERIFY(!runSolver(model,errorMessage));
    QVERIFY2(errorMessage.contains(RProblem::getName(problemType)) && errorMessage.contains("two fluids"),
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
    QTest::addColumn<double>("surfaceTension");
    QTest::addColumn<uint>("expected");

    QTest::newRow("short") << 0.01 << 0.0 << 0u;
    QTest::newRow("long") << 0.2 << 0.0 << 1u;
    QTest::newRow("short for surface tension") << 0.01 << 0.072 << 0u;
    QTest::newRow("long for surface tension") << 0.01 << 1.0e5 << 1u;
}

void TestSolverFluidInterface::longTimeStepIsReported()
{
    QFETCH(double,timeStepSize);
    QFETCH(double,surfaceTension);
    QFETCH(uint,expected);

    RModel model = buildLayers(6,water,air);
    model.getProblemSetup().getFluidSetup().setSurfaceTension(surfaceTension);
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

void TestSolverFluidInterface::flatInterfaceDoesNotPull_data()
{
    layersStayAtRest_data();
}

void TestSolverFluidInterface::flatInterfaceDoesNotPull()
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
    // Ten times more than water has.
    model.getProblemSetup().getFluidSetup().setSurfaceTension(0.72);

    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    // Density changes over several elements, where weight is balanced less exactly than
    // in layers without surface tension. Free fall would reach 0.5 m/s in this time.
    QCOMPARE_LT(findSpeed(model),0.01);
    QCOMPARE_LT(std::abs(volumes.back() - 0.5/n),5.0e-3*0.5/n);
}

//! Quarter of a cylindrical drop with planes of symmetry on the left and at the bottom.
static RModel buildDrop(uint n, double size, const Fluid &drop, const Fluid &around, double a, double b)
{
    const Tank tank = { n, n, size/n };
    RModel model = buildTank(tank,{ drop, around },[a,b](double x, double y) { return std::hypot(x/a,y/b) < 1.0 ? 0u : 1u; },0.0);
    for (Side side : { Left, Right, Bottom, Sides })
    {
        setBoundary(model,side,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    }
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    return model;
}

void TestSolverFluidInterface::dropAtRest_data()
{
    QTest::addColumn<double>("density");
    QTest::addColumn<double>("viscosity");

    QTest::newRow("similar fluids") << 0.9 << 0.2;
    QTest::newRow("in light fluid") << 1.0e-3 << 2.0e-3;
}

//! Pressure in a cylindrical drop is higher by surface tension divided by its radius.
void TestSolverFluidInterface::dropAtRest()
{
    QFETCH(double,density);
    QFETCH(double,viscosity);

    const uint n = 12;
    const double size = 2.0;
    const double surfaceTension = 1.0;
    RModel model = buildDrop(n,size,{ 1.0, 0.2 },{ density, viscosity },1.0,1.0);
    model.getProblemSetup().getFluidSetup().setSurfaceTension(surfaceTension);
    setUpTimeSolver(model,50,0.05);

    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    QCOMPARE(nStepWarnings,0u);

    // Elements make a drop with steps, which surface tension smooths out.
    const double radius = std::sqrt(4.0 * volumes.back() / (size/n) / std::acos(-1.0));
    const double pressure = value(model,R_VARIABLE_PRESSURE,0);
    qInfo("pressure %g, expected %g, speed %g",pressure,surfaceTension/radius,findSpeed(model));
    QCOMPARE_LT(std::abs(pressure - surfaceTension/radius),0.08*surfaceTension/radius);
    // Speed of waves on the drop is about 1.
    QCOMPARE_LT(findSpeed(model),0.03);
    QCOMPARE_LT(std::abs(volumes.back() - volumes.front()),1.0e-3*volumes.front());
}

//! Water drop of radius 1 mm in air. H. Lamb, Hydrodynamics, 1932: an elliptic cylinder
//! oscillates with angular frequency sqrt(6*sigma/((rho1 + rho2)*R^3)).
void TestSolverFluidInterface::dropOscillates()
{
    const uint n = 16;
    const double radius = 1.0e-3;
    const double size = 2.5*radius;
    const double surfaceTension = 0.072;
    const double dt = 1.0e-4;
    RModel model = buildDrop(n,size,water,air,1.1*radius,radius/1.1);
    model.getProblemSetup().getFluidSetup().setSurfaceTension(surfaceTension);
    setUpTimeSolver(model,80,dt);

    // Difference of its second moments is positive when the drop is wide and negative when it is high.
    std::vector<double> times;
    std::vector<double> shapes;
    stepFinished = [&]()
    {
        double shape = 0.0;
        for (uint i=0;i<=n;i++)
        {
            for (uint j=0;j<=n;j++)
            {
                const double weight = ((i == 0 || i == n) ? 0.5 : 1.0) * ((j == 0 || j == n) ? 0.5 : 1.0);
                shape += weight * value(model,R_VARIABLE_VOF,i+(n+1)*j) * (double(i*i) - double(j*j));
            }
        }
        times.push_back((times.size() + 1) * dt);
        shapes.push_back(shape);
    };
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    stepFinished = nullptr;
    QCOMPARE(nStepWarnings,0u);

    std::vector<double> zeros;
    for (size_t i=1;i<times.size();i++)
    {
        if (shapes[i] * shapes[i-1] < 0.0)
        {
            zeros.push_back(times[i-1] + dt * shapes[i-1] / (shapes[i-1] - shapes[i]));
        }
    }
    QCOMPARE(zeros.size(),size_t(2));
    const double halfPeriod = std::acos(-1.0) / std::sqrt(6.0 * surfaceTension / ((water.density + air.density) * std::pow(radius,3)));
    qInfo("half of the period %g, expected %g",zeros[1]-zeros[0],halfPeriod);
    QCOMPARE_LT(std::abs(zeros[1] - zeros[0] - halfPeriod),0.12*halfPeriod);
    // Water damps the oscillation only a little.
    QCOMPARE_LT(*std::min_element(shapes.begin(),shapes.end()),-0.7*shapes.front());
    QCOMPARE_LT(std::abs(volumes.back() - volumes.front()),1.0e-3*volumes.front());
}

//! Half of a cylindrical drop on the bottom, with the plane of symmetry on the left.
static RModel buildDropOnWall(const Tank &tank, bool friction, double angle, double viscosity = 0.2)
{
    RModel model = buildTank(tank,{ { 1.0, viscosity }, { 0.1, 0.1*viscosity } },[](double x, double y) { return std::hypot(x,y) < 1.0 ? 0u : 1u; },0.0);
    for (Side side : { Left, Right, Sides })
    {
        setBoundary(model,side,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    }
    setBoundary(model,Bottom,friction ? R_BOUNDARY_CONDITION_WALL : R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Bottom,R_BOUNDARY_CONDITION_CONTACT_ANGLE,angle);
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    model.getProblemSetup().getFluidSetup().setSurfaceTension(1.0);
    return model;
}

void TestSolverFluidInterface::dropOnWall_data()
{
    QTest::addColumn<double>("angle");
    QTest::addColumn<bool>("friction");
    QTest::addColumn<double>("tolerance");

    // Flat drops stopped at 38 degrees, and at 45 degrees with friction, when the angle
    // depended on thickness of the interface.
    QTest::newRow("30 degrees") << 30.0 << false << 4.0;
    for (double angle : { 45.0, 60.0, 120.0, 135.0 })
    {
        QTest::addRow("%g degrees",angle) << angle << false << 8.0;
    }
    QTest::newRow("30 degrees, friction") << 30.0 << true << 8.0;
    QTest::newRow("60 degrees, friction") << 60.0 << true << 8.0;
    QTest::newRow("120 degrees, friction") << 120.0 << true << 8.0;
}

//! A half circle spreads or draws together until it has its contact angle. It is a segment
//! of a circle then, with the angle given by its height and width.
void TestSolverFluidInterface::dropOnWall()
{
    QFETCH(double,angle);
    QFETCH(bool,friction);
    QFETCH(double,tolerance);

    // A flat drop needs space, it must not reach the other walls.
    const Tank tank = (angle < 50.0) ? Tank{ 19, 8, 1.0/6.0 } : Tank{ 10, 13, 1.0/6.0 };
    // Viscosity stops the drop soon after it gets its shape. Friction does the same.
    RModel model = buildDropOnWall(tank,friction,angle,friction ? 0.2 : 1.0);
    setUpTimeSolver(model,60,friction ? 0.12 : 0.15);
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    // Distance from the corner to the interface along the bottom and the left side.
    const auto findDistance = [&](uint n, const std::function<uint(uint)> &findNode)
    {
        for (uint i=n;i>0;i--)
        {
            const double f1 = value(model,R_VARIABLE_VOF,findNode(i-1));
            const double f2 = value(model,R_VARIABLE_VOF,findNode(i));
            if (f1 >= 50.0 && f2 < 50.0)
            {
                return (i - 1 + (f1 - 50.0) / (f1 - f2)) * tank.h;
            }
        }
        return 0.0;
    };
    const double width = findDistance(tank.nx,[&](uint i) { return tank.node(i,0,0); });
    const double height = findDistance(tank.ny,[&](uint j) { return tank.node(0,j,0); });
    const double computed = 2.0 * std::atan2(height,width) * 180.0 / std::acos(-1.0);
    qInfo("angle %g, width %g, height %g, speed %g",computed,width,height,findSpeed(model));
    QCOMPARE_LT(std::abs(computed - angle),tolerance);
    QCOMPARE_LT(std::abs(volumes.back() - volumes.front()),1.0e-3*volumes.front());
}

//! Quarter of a round drop on the bottom of the tank. Without a contact angle the bottom is
//! a plane of symmetry too. Surface tension and density of the drop are 1.
static RModel buildRoundDrop(const Tank &tank, double viscosity, const Fluid &around, const std::function<bool(double,double)> &isDrop, RBoundaryConditionType bottom = R_BOUNDARY_CONDITION_WALL_FRICTIONLESS)
{
    RModel model = buildTank(tank,{ { 1.0, viscosity }, around },
                             [&isDrop](double x, double y, double z) { return isDrop(std::hypot(x,z),y) ? 0u : 1u; },0.0);
    for (Side side : { Left, Right, Bottom, Sides })
    {
        setBoundary(model,side,(side == Bottom) ? bottom : R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    }
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    model.getProblemSetup().getFluidSetup().setSurfaceTension(1.0);
    return model;
}

//! Distance from the corner of the tank to the end of the drop along the edge with given
//! difference of nodes.
static double findEnd(const RModel &model, const Tank &tank, uint nNodes, uint nodeStep)
{
    for (uint i=nNodes;i>0;i--)
    {
        const double inner = value(model,R_VARIABLE_VOF,(i-1)*nodeStep);
        const double outer = value(model,R_VARIABLE_VOF,i*nodeStep);
        if (inner >= 50.0 && outer < 50.0)
        {
            return (i - 1 + (inner - 50.0) / (inner - outer)) * tank.h;
        }
    }
    return 0.0;
}

//! Pressure in a round drop is 2*sigma/R.
void TestSolverFluidInterface::roundDropAtRest()
{
    const Tank tank = { 11, 11, 1.0/6.0, 11 };
    RModel model = buildRoundDrop(tank,0.2,{ 0.1, 0.02 },[](double r, double y) { return std::hypot(r,y) < 1.0; });
    setUpTimeSolver(model,30,0.05);

    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    QCOMPARE(nStepWarnings,0u);

    const double radius = std::cbrt(6.0 * volumes.back() / std::acos(-1.0));
    const double pressure = value(model,R_VARIABLE_PRESSURE,0);
    qInfo("pressure %g, expected %g, speed %g",pressure,2.0/radius,findSpeed(model));
    QCOMPARE_LT(std::abs(pressure - 2.0/radius),0.08*2.0/radius);
    QCOMPARE_LT(findSpeed(model),0.12);
    QCOMPARE_LT(std::abs(volumes.back() - volumes.front()),1.0e-3*volumes.front());
}

//! H. Lamb, Hydrodynamics, 1932: a flattened round drop oscillates with angular frequency
//! sqrt(24*sigma/((3*rho1 + 2*rho2)*R^3)).
void TestSolverFluidInterface::roundDropOscillates()
{
    const Tank tank = { 9, 9, 0.2, 9 };
    const double density = 0.001;
    const double dt = 0.04;
    RModel model = buildRoundDrop(tank,0.01,{ density, 1.0e-5 },[](double r, double y) { return std::hypot(r/1.1,y*1.21) < 1.0; });
    setUpTimeSolver(model,75,dt);

    // Difference of second moments of the drop. It is negative when the drop is flat.
    std::vector<double> shapes;
    stepFinished = [&]()
    {
        double shape = 0.0;
        for (uint k=0;k<=tank.nz;k++)
        {
            for (uint j=0;j<=tank.ny;j++)
            {
                for (uint i=0;i<=tank.nx;i++)
                {
                    const double weight = ((i == 0 || i == tank.nx) ? 0.5 : 1.0) * ((j == 0 || j == tank.ny) ? 0.5 : 1.0)
                                        * ((k == 0 || k == tank.nz) ? 0.5 : 1.0);
                    shape += weight * value(model,R_VARIABLE_VOF,tank.node(i,j,k)) * (double(j*j) - 0.5*double(i*i + k*k));
                }
            }
        }
        shapes.push_back(shape);
    };
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    stepFinished = nullptr;

    std::vector<double> zeros;
    for (size_t i=1;i<shapes.size();i++)
    {
        if (shapes[i] * shapes[i-1] < 0.0)
        {
            zeros.push_back((i + shapes[i-1] / (shapes[i-1] - shapes[i])) * dt);
        }
    }
    QCOMPARE_GE(zeros.size(),size_t(3));
    const double period = 2.0 * std::acos(-1.0) / std::sqrt(24.0 / (3.0 + 2.0*density));
    qInfo("period %g, expected %g",zeros[2]-zeros[0],period);
    QCOMPARE_LT(std::abs(zeros[2] - zeros[0] - period),0.12*period);
}

void TestSolverFluidInterface::roundDropOnWall_data()
{
    QTest::addColumn<double>("angle");
    QTest::addColumn<bool>("friction");

    QTest::newRow("60 degrees") << 60.0 << false;
    QTest::newRow("60 degrees, friction") << 60.0 << true;
    QTest::newRow("120 degrees") << 120.0 << false;
}

//! A drop which starts 10 degrees from its contact angle finds it. Flat drops with a smaller
//! angle would need a much finer mesh.
void TestSolverFluidInterface::roundDropOnWall()
{
    QFETCH(double,angle);
    QFETCH(bool,friction);

    const double pi = std::acos(-1.0);
    const Tank tank = (angle < 90.0) ? Tank{ 10, 7, 0.2, 10 } : Tank{ 8, 10, 0.2, 8 };
    // The drop has the volume of a hemisphere with the radius of 1.
    const double c = std::cos((angle + (angle < 90.0 ? 10.0 : -10.0)) * pi / 180.0);
    const double radius = std::cbrt(2.0 / ((2.0 + c) * (1.0 - c) * (1.0 - c)));
    RModel model = buildRoundDrop(tank,0.5,{ 0.1, 0.05 },[&](double r, double y) { return std::hypot(r,y + radius*c) < radius; },
                                  friction ? R_BOUNDARY_CONDITION_WALL : R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Bottom,R_BOUNDARY_CONDITION_CONTACT_ANGLE,angle);
    setUpTimeSolver(model,75,0.06);

    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    const double width = findEnd(model,tank,tank.nx,tank.node(1,0,0));
    const double depth = findEnd(model,tank,tank.nz,tank.node(0,0,1));
    const double height = findEnd(model,tank,tank.ny,tank.node(0,1,0));
    // A sphere cut by the wall.
    const double computed = 2.0 * std::atan2(height,0.5*(width + depth)) * 180.0 / pi;
    qInfo("angle %g, width %g, depth %g, height %g, speed %g",computed,width,depth,height,findSpeed(model));
    QCOMPARE_LT(std::abs(width - depth),0.02*width);
    QCOMPARE_LT(std::abs(computed - angle),8.0);
    QCOMPARE_LT(findSpeed(model),0.05);
    QCOMPARE_LT(std::abs(volumes.back() - volumes.front()),2.0e-3*volumes.front());
}

void TestSolverFluidInterface::wavesOnInterface_data()
{
    QTest::addColumn<double>("density");
    QTest::addColumn<double>("surfaceTension");
    QTest::addColumn<double>("tolerance");

    QTest::newRow("light fluid above") << 0.001 << 0.0 << 0.06;
    QTest::newRow("tenth of density above") << 0.1 << 0.0 << 0.05;
    // Density spread over the thickness of the interface would make it 14 % longer.
    QTest::newRow("half of density above") << 0.5 << 0.0 << 0.08;
    // Curvature which stays behind the interface would make them 20 % longer.
    QTest::newRow("surface tension, light fluid above") << 0.001 << 1.0 << 0.15;
    QTest::newRow("surface tension, tenth of density above") << 0.1 << 1.0 << 0.14;
    QTest::newRow("surface tension, half of density above") << 0.5 << 1.0 << 0.14;
}

//! Low waves driven by gravity or by surface tension. H. Lamb, Hydrodynamics, 1932: angular frequency is
//! sqrt(g*k*(rho1 - rho2)/(rho1 + rho2)*tanh(k*depth)).
void TestSolverFluidInterface::wavesOnInterface()
{
    QFETCH(double,density);
    QFETCH(double,surfaceTension);
    QFETCH(double,tolerance);

    const double pi = std::acos(-1.0);
    const Tank tank = { 10, 20, 0.1 };
    const double dt = 0.02;
    RModel model = buildTank(tank,{ { 1.0, 1.0e-3 }, { density, 1.0e-3*density } },[](double, double y) { return y < 1.0 ? 0u : 1u; },(surfaceTension > 0.0) ? 0.0 : gravity);
    for (uint i=0;i<model.getNNodes();i++)
    {
        RNode &node = model.getNode(i);
        node.set(node.getX(),node.getY() + 0.05 * std::cos(pi*node.getX()) * (1.0 - std::abs(node.getY() - 1.0)),node.getZ());
    }
    for (Side side : { Left, Right, Bottom, Sides })
    {
        setBoundary(model,side,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    }
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    model.getProblemSetup().getFluidSetup().setSurfaceTension(surfaceTension);
    setUpTimeSolver(model,(density > 0.3) ? 90 : 70,dt);

    // Part of the level of the lower fluid which has the shape of the wave.
    std::vector<double> waves;
    stepFinished = [&]()
    {
        double wave = 0.0;
        for (uint i=0;i<=tank.nx;i++)
        {
            double level = 0.0;
            for (uint j=0;j<tank.ny;j++)
            {
                const uint n0 = tank.node(i,j);
                const uint n1 = tank.node(i,j+1);
                level += 0.005 * (value(model,R_VARIABLE_VOF,n0) + value(model,R_VARIABLE_VOF,n1))
                       * (model.getNode(n1).getY() - model.getNode(n0).getY());
            }
            wave += ((i == 0 || i == tank.nx) ? 0.5 : 1.0) * level * std::cos(pi*i*tank.h);
        }
        waves.push_back(wave);
    };
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    stepFinished = nullptr;

    std::vector<double> zeros;
    for (size_t i=1;i<waves.size();i++)
    {
        if (waves[i] * waves[i-1] < 0.0)
        {
            zeros.push_back((i + waves[i-1] / (waves[i-1] - waves[i])) * dt);
        }
    }
    QCOMPARE_GE(zeros.size(),size_t(2));
    const double pull = (surfaceTension > 0.0) ? surfaceTension * pi*pi*pi : gravity * pi * (1.0 - density);
    const double halfPeriod = pi / std::sqrt(pull / (1.0 + density) * std::tanh(pi));
    qInfo("half of the period %g, expected %g",zeros[1]-zeros[0],halfPeriod);
    QCOMPARE_LT(std::abs(zeros[1] - zeros[0] - halfPeriod),tolerance*halfPeriod);
}

//! A drop of one element is too small to have an interface, but it has to keep its weight.
void TestSolverFluidInterface::smallDropSinks()
{
    const Tank tank = { 7, 12, 0.1 };
    RModel model = buildTank(tank,{ { 1.0, 1.0e-3 }, { 0.5, 5.0e-4 } },[](double x, double y)
                             { return (std::abs(x - 0.35) < 0.05 && std::abs(y - 0.75) < 0.05) ? 0u : 1u; },gravity);
    for (Side side : { Left, Right, Bottom, Sides })
    {
        setBoundary(model,side,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    }
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);
    setUpTimeSolver(model,15,0.02);

    std::vector<double> heights;
    double largest = 0.0;
    stepFinished = [&]()
    {
        double sum = 0.0;
        double moment = 0.0;
        for (uint i=0;i<model.getNNodes();i++)
        {
            const double f = value(model,R_VARIABLE_VOF,i);
            sum += f;
            moment += f * model.getNode(i).getY();
            largest = std::max(largest,f);
        }
        heights.push_back(moment / sum);
    };
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    stepFinished = nullptr;

    qInfo("sank by %g of an element, largest volume fraction %g %%",(heights.front() - heights.back())/tank.h,largest);
    QCOMPARE_LT(largest,50.0);
    QCOMPARE_GT(heights.front() - heights.back(),0.2*tank.h);
}

void TestSolverFluidInterface::wrongContactAngleIsRefused()
{
    RModel model = buildDropOnWall({ 6, 6, 0.3 },false,200.0);
    setUpTimeSolver(model,1,0.05);
    QString errorMessage;
    QVERIFY(!runAndReadLog(model,errorMessage));
    QVERIFY2(errorMessage.contains("Contact angle"),errorMessage.toUtf8().constData());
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

//! Set heat capacity and conductivity of a fluid and its temperature at the beginning.
static void setHeat(RModel &model, uint volumeID, double capacity, double conductivity, double temperature)
{
    RMaterial material(model.getVolume(volumeID).getMaterial());
    RMaterialProperty heatCapacity(RMaterialProperty::HeatCapacity);
    heatCapacity.add(293.15,capacity);
    material.add(heatCapacity);
    RMaterialProperty thermalConductivity(RMaterialProperty::ThermalConductivity);
    thermalConductivity.add(293.15,conductivity);
    material.add(thermalConductivity);
    model.getVolume(volumeID).setMaterial(material);

    RInitialCondition condition(R_INITIAL_CONDITION_TEMPERATURE);
    RConditionComponent &component = condition.getComponent(condition.findComponentPosition(R_VARIABLE_TEMPERATURE));
    while (component.size() > 0)
    {
        component.remove(uint(0));
    }
    component.add(0.0,temperature);
    model.getVolume(volumeID).addInitialCondition(condition);
}

static void addHeatTask(RModel &model)
{
    RProblemTaskItem taskTree = model.getProblemTaskTree();
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID_HEAT));
    model.setProblemTaskTree(taskTree);
    model.getProblemSetup().getFluidSetup().setInterfaceTracking(true);

    // Temperature at the beginning is given by volumes, not by environment of their surfaces.
    for (uint i=0;i<model.getNSurfaces();i++)
    {
        model.getSurface(i).removeEnvironmentCondition(R_ENVIRONMENT_CONDITION_TEMPERATURE);
    }
}

static void setTemperature(RModel &model, Side side, double temperature)
{
    RBoundaryCondition condition(R_BOUNDARY_CONDITION_TEMPERATURE);
    condition.getComponent(condition.findComponentPosition(R_VARIABLE_TEMPERATURE)).add(0.0,temperature);
    model.getSurface(side).addBoundaryCondition(condition);
}

//! Mean temperature of the denser and of the lighter fluid.
static std::array<double,2> findMeanTemperatures(const RModel &model)
{
    RRVector fraction(model.getNNodes());
    for (uint i=0;i<model.getNNodes();i++)
    {
        fraction[i] = 0.01 * value(model,R_VARIABLE_VOF,i);
    }
    RRVector sharpFraction;
    RFluidPair::findSharpFraction(model,RBVector(model.getNElements(),true),fraction,sharpFraction);
    std::array<double,2> heat = { 0.0, 0.0 };
    std::array<double,2> volumes = { 0.0, 0.0 };
    for (uint i=0;i<model.getNElements();i++)
    {
        const RElement &element = model.getElement(i);
        double volume = 0.0;
        if (!R_ELEMENT_TYPE_IS_VOLUME(element.getType()) || !element.findVolume(model.getNodes(),volume))
        {
            continue;
        }
        const RElementShapeDerivation derivation(element,model.getNodes(),R_PROBLEM_FLUID);
        const double share = RFluidPair::findShare(element,derivation,fraction,sharpFraction).volume;
        double mean = 0.0;
        for (uint j=0;j<element.size();j++)
        {
            mean += value(model,R_VARIABLE_TEMPERATURE,element.getNodeId(j)) / double(element.size());
        }
        heat[0] += share * volume * mean;
        heat[1] += (1.0 - share) * volume * mean;
        volumes[0] += share * volume;
        volumes[1] += (1.0 - share) * volume;
    }
    return { heat[0] / volumes[0], heat[1] / volumes[1] };
}

void TestSolverFluidInterface::wrongHeatPropertiesAreRejected_data()
{
    QTest::addColumn<int>("nFluids");
    QTest::addColumn<bool>("conductivity");
    QTest::addColumn<QString>("expected");

    QTest::newRow("no conductivity") << 2 << false << "has no property";
    // The third one differs only in thermal properties.
    QTest::newRow("three fluids") << 3 << true << "volumes of the model have 3";
}

void TestSolverFluidInterface::wrongHeatPropertiesAreRejected()
{
    QFETCH(int,nFluids);
    QFETCH(bool,conductivity);
    QFETCH(QString,expected);

    const Tank tank = { 3, 3, 1.0 };
    RModel model = buildTank(tank,{ water, air, air },[](double, double y) { return uint(y); },gravity);
    for (Side side : { Left, Right, Bottom, Sides })
    {
        setBoundary(model,side,R_BOUNDARY_CONDITION_WALL);
    }
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    setUpTimeSolver(model,1,0.01);
    setHeat(model,0,4180.0,0.6,300.0);
    if (conductivity)
    {
        setHeat(model,1,1005.0,0.026,300.0);
        setHeat(model,2,1005.0,(nFluids == 3) ? 0.05 : 0.026,300.0);
    }
    addHeatTask(model);

    QString errorMessage;
    QVERIFY(!runSolver(model,errorMessage));
    QVERIFY2(errorMessage.contains(expected),errorMessage.toUtf8().constData());
}

//! Tank which is filled by the lower fluid. It enters at the bottom with the given temperature.
static RModel buildFilling(uint n, double temperature)
{
    RModel model = buildLayers(n,water,air);
    model.getSurface(Bottom).removeBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Bottom,R_BOUNDARY_CONDITION_INFLOW_VELOCITY,0.5);
    setBoundary(model,Right,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    setTemperature(model,Bottom,temperature);
    setUpTimeSolver(model,25,0.02);
    return model;
}

static const double hot = 350.0;
static const double cold = 300.0;

void TestSolverFluidInterface::heatIsConductedThroughBothFluids()
{
    // Heat capacity is so small that conduction is steady at every moment, while the interface
    // moves through elements.
    const uint n = 8;
    const double conductivity[2] = { 0.6, 0.026 };
    RModel model = buildFilling(n,hot);
    setTemperature(model,Top,cold);
    setHeat(model,0,1.0e-6,conductivity[0],hot);
    setHeat(model,1,1.0e-6,conductivity[1],cold);
    addHeatTask(model);

    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    const double level = volumes.back() * n;
    const double flux = (hot - cold) / (level / conductivity[0] + (1.0 - level) / conductivity[1]);
    double maxDifference = 0.0;
    for (uint i=0;i<model.getNNodes();i++)
    {
        const double y = position(model,i)[1];
        const double exact = (y < level) ? hot - flux * y / conductivity[0] : cold + flux * (1.0 - y) / conductivity[1];
        maxDifference = std::max(maxDifference,std::abs(value(model,R_VARIABLE_TEMPERATURE,i) - exact));
    }
    qInfo("largest difference %g K",maxDifference);
    QCOMPARE_LT(maxDifference,0.06*(hot - cold));
}

void TestSolverFluidInterface::temperatureOfTouchingFluids()
{
    // Two fluids which do not move. Each has its own temperature at the beginning.
    const uint n = 16;
    const Fluid other = { 800.0, 1.0e-3 };
    const double capacity[2] = { 4000.0, 1000.0 };
    const double diffusivity[2] = { 0.01, 0.02 };
    RModel model = buildLayers(n,water,other);
    setBoundary(model,Right,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    setHeat(model,0,capacity[0],water.density*capacity[0]*diffusivity[0],hot);
    setHeat(model,1,capacity[1],other.density*capacity[1]*diffusivity[1],cold);
    addHeatTask(model);
    const uint nSteps = 40;
    const double dt = 0.01;
    setUpTimeSolver(model,nSteps,dt);

    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    const double effusivity[2] = { water.density*capacity[0]*std::sqrt(diffusivity[0]), other.density*capacity[1]*std::sqrt(diffusivity[1]) };
    const double contact = (effusivity[0] * hot + effusivity[1] * cold) / (effusivity[0] + effusivity[1]);
    double maxDifference = 0.0;
    for (uint i=0;i<model.getNNodes();i++)
    {
        const double y = position(model,i)[1] - 0.5;
        const double exact = contact + ((y < 0.0) ? hot - contact : cold - contact)
                                     * std::erf(std::abs(y) / std::sqrt(4.0 * diffusivity[(y < 0.0) ? 0 : 1] * nSteps * dt));
        maxDifference = std::max(maxDifference,std::abs(value(model,R_VARIABLE_TEMPERATURE,i) - exact));
    }
    qInfo("largest difference %g K",maxDifference);
    QCOMPARE_LT(maxDifference,0.03*(hot - cold));
}

void TestSolverFluidInterface::heatMovesWithFluid()
{
    const uint n = 8;
    RModel model = buildFilling(n,hot);
    setHeat(model,0,4180.0,0.6,hot);
    setHeat(model,1,1005.0,0.026,cold);
    addHeatTask(model);

    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    // Water replaced a half of air. Air is heated only next to it, but the mesh spreads that
    // over two or three elements.
    const double level = volumes.back() * n;
    QCOMPARE_GT(level,0.74);
    for (uint i=0;i<model.getNNodes();i++)
    {
        const double y = position(model,i)[1];
        const double temperature = value(model,R_VARIABLE_TEMPERATURE,i);
        if (y < level)
        {
            QCOMPARE_LT(std::abs(temperature - hot),0.01*(hot - cold));
        }
        else if (y - level > 1.5/n)
        {
            QCOMPARE_LT(temperature - cold,0.4*(hot - cold));
        }
    }
}

void TestSolverFluidInterface::fluidKeepsItsHeat_data()
{
    QTest::addColumn<double>("waterTemperature");
    QTest::addColumn<double>("airTemperature");

    QTest::newRow("hot water") << hot << cold;
    QTest::newRow("cold water") << cold << hot;
}

//! Column of water which falls to air of other temperature. Air has too little heat to change
//! temperature of water. Without balance of heat it changed by 1.7 K.
void TestSolverFluidInterface::fluidKeepsItsHeat()
{
    QFETCH(double,waterTemperature);
    QFETCH(double,airTemperature);

    const double a = 0.05715;
    const uint n = 6;
    const Tank tank = { 5*n, 3*n, a/n };
    RModel model = buildTank(tank,{ water, air },[a](double x, double y) { return (x < a && y < 2.0*a) ? 0u : 1u; },gravity);
    for (Side side : { Left, Right, Bottom, Sides })
    {
        setBoundary(model,side,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    }
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    setHeat(model,0,4180.0,0.6,waterTemperature);
    setHeat(model,1,1005.0,0.026,airTemperature);
    addHeatTask(model);
    setUpTimeSolver(model,40,0.005);

    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    const std::array<double,2> mean = findMeanTemperatures(model);
    double lowest = hot;
    double highest = cold;
    for (uint i=0;i<model.getNNodes();i++)
    {
        lowest = std::min(lowest,value(model,R_VARIABLE_TEMPERATURE,i));
        highest = std::max(highest,value(model,R_VARIABLE_TEMPERATURE,i));
    }
    qInfo("mean temperature of water %g K, of air %g K, temperatures from %g to %g K",mean[0],mean[1],lowest,highest);
    QCOMPARE_LT(std::abs(mean[0] - waterTemperature),0.006*(hot - cold));
    QCOMPARE_GT(lowest,cold - 0.05*(hot - cold));
    QCOMPARE_LT(highest,hot + 0.05*(hot - cold));
}

void TestSolverFluidInterface::propertiesFollowTemperature()
{
    // Cold fluids at rest are heated to the temperature of the bottom.
    const double hotDensity = 900.0;
    RModel model = buildLayers(6,water,air);
    setBoundary(model,Right,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    setTemperature(model,Bottom,hot);
    setHeat(model,0,1.0e-6,1000.0,cold);
    setHeat(model,1,1.0e-6,1000.0,cold);
    RMaterial material(model.getVolume(0).getMaterial());
    RMaterialProperty density(RMaterialProperty::Density);
    density.clear();
    density.add(cold,water.density);
    density.add(hot,hotDensity);
    material.add(density);
    model.getVolume(0).setMaterial(material);
    addHeatTask(model);
    setUpTimeSolver(model,3,0.01);

    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());
    const double pressure = 0.5 * gravity * (hotDensity + air.density);
    QCOMPARE_LT(std::abs(value(model,R_VARIABLE_PRESSURE,0) - pressure),1.0e-4*pressure);
}

void TestSolverFluidInterface::restartContinuesWithHeat()
{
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
        setBoundary(models[i],Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
        setHeat(models[i],0,4180.0,0.6,hot);
        setHeat(models[i],1,1005.0,0.026,cold);
        addHeatTask(models[i]);
    }

    QString errorMessage;
    setUpTimeSolver(models[0],nSteps,0.01);
    QVERIFY2(runAndReadLog(models[0],errorMessage),errorMessage.toUtf8().constData());

    setUpTimeSolver(models[1],nSteps/2,0.01);
    QVERIFY2(runAndReadLog(models[1],errorMessage),errorMessage.toUtf8().constData());
    models[1].getProblemSetup().setRestart(true);
    QVERIFY2(runAndReadLog(models[1],errorMessage),errorMessage.toUtf8().constData());

    const double difference = findMeanTemperatures(models[0])[0] - findMeanTemperatures(models[1])[0];
    qInfo("mean temperature of water differs by %g K",difference);
    QCOMPARE_LT(std::abs(difference),0.01*(hot - cold));
}

//! Tank with water, air and a solid wall, which is the third volume. Wall between the solid and fluids
//! is the sixth surface. Heat is solved in the solid by its own task, unless it is solved in everything.
static RModel buildHeatedWall(const Tank &tank, const std::function<uint(double,double)> &findVolume, double g, double conductivityScale, uint nIterations)
{
    RModel model = buildTank(tank,{ water, air, water },findVolume,g);
    for (uint k=0;k<tank.nz;k++)
    {
        for (uint j=0;j<tank.ny;j++)
        {
            for (uint i=1;i<tank.nx;i++)
            {
                if ((findVolume((i-0.5)*tank.h,(j+0.5)*tank.h) == 2) != (findVolume((i+0.5)*tank.h,(j+0.5)*tank.h) == 2))
                {
                    addQuad(model,Sides+1,tank.node(i,j,k),tank.node(i,j,k+1),tank.node(i,j+1,k+1),tank.node(i,j+1,k));
                }
            }
        }
        for (uint i=0;i<tank.nx;i++)
        {
            for (uint j=1;j<tank.ny;j++)
            {
                if ((findVolume((i+0.5)*tank.h,(j-0.5)*tank.h) == 2) != (findVolume((i+0.5)*tank.h,(j+0.5)*tank.h) == 2))
                {
                    addQuad(model,Sides+1,tank.node(i,j,k),tank.node(i+1,j,k),tank.node(i+1,j,k+1),tank.node(i,j,k+1));
                }
            }
        }
    }
    setHeat(model,0,4180.0,0.6*conductivityScale,cold);
    setHeat(model,1,1005.0,0.026*conductivityScale,cold);

    const double solidValues[4] = { 2700.0, 900.0, 15.0*conductivityScale, 0.5 };
    const RMaterialProperty::Type solidTypes[4] = { RMaterialProperty::Density, RMaterialProperty::HeatCapacity,
                                                    RMaterialProperty::ThermalConductivity, RMaterialProperty::Emissivity };
    RMaterial solid(RMaterial::Solid);
    for (uint i=0;i<4;i++)
    {
        RMaterialProperty property(solidTypes[i]);
        property.clear();
        property.add(293.15,solidValues[i]);
        solid.add(property);
    }
    setHeat(model,2,solidValues[1],solidValues[2],cold);
    model.getVolume(2).setMaterial(solid);

    const bool coupled = (nIterations > 0);
    if (!coupled)
    {
        // Fluids are replaced by solids with the same properties
        for (uint i=0;i<2;i++)
        {
            RMaterial material(solid);
            for (uint j=0;j<3;j++)
            {
                const RMaterial &fluid = model.getVolume(i).getMaterial();
                material.add(fluid.get(fluid.findPosition(solidTypes[j])));
            }
            model.getVolume(i).setMaterial(material);
        }
    }
    addHeatTask(model);
    RProblemTaskItem taskTree;
    taskTree.setNIterations(std::max(nIterations,1u));
    taskTree.setCvgValue(1.0e-7);
    if (coupled)
    {
        taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID));
        taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID_HEAT));
    }
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_HEAT));
    model.setProblemTaskTree(taskTree);
    model.getProblemSetup().getFluidSetup().setInterfaceTracking(coupled);
    for (uint i=0;i<model.getNSurfaces();i++)
    {
        model.getSurface(i).setMaterial(RMaterial());
        model.getSurface(i).removeEnvironmentCondition(R_ENVIRONMENT_CONDITION_TEMPERATURE);
    }
    for (Side side : { Left, Right, Bottom, Sides })
    {
        setBoundary(model,side,R_BOUNDARY_CONDITION_WALL_FRICTIONLESS);
    }
    setBoundary(model,Top,R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    model.getSurface(Sides+1).addBoundaryCondition(RBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS));
    if (coupled)
    {
        model.getSurface(Sides+1).addBoundaryCondition(RBoundaryCondition(R_BOUNDARY_CONDITION_CONVECTION_FORCED));
    }
    model.getMatrixSolverConf(RMatrixSolverConf::CG).setOutputFrequency(0);
    return model;
}

void TestSolverFluidInterface::solidHeatsFluidsAtRest_data()
{
    QTest::addColumn<bool>("below");
    QTest::addColumn<uint>("n");
    QTest::addColumn<double>("timeStepSize");
    QTest::addColumn<int>("approximation");

    QTest::newRow("solid below") << true << 1u << 200.0 << int(R_TIME_MARCH_BACKWARD);
    QTest::newRow("solid at the side") << false << 1u << 200.0 << int(R_TIME_MARCH_BACKWARD);
    QTest::newRow("central difference") << false << 1u << 200.0 << int(R_TIME_MARCH_CENTRAL);
    // Heat gets only to the first elements of water.
    QTest::newRow("short time step") << false << 2u << 10.0 << int(R_TIME_MARCH_BACKWARD);
}

//! Fluids at rest conduct heat as solids do, so heat of everything can be solved at once by one task.
void TestSolverFluidInterface::solidHeatsFluidsAtRest()
{
    QFETCH(bool,below);
    QFETCH(uint,n);
    QFETCH(double,timeStepSize);
    QFETCH(int,approximation);

    const Tank tank = { 8*n, 8*n, 0.01/n };
    const auto findVolume = [below](double x, double y)
    {
        return ((below ? y : x) < 0.02) ? 2u : ((y < 0.05) ? 0u : 1u);
    };
    std::vector<RModel> models;
    for (uint nIterations : { 0, 20, 40 })
    {
        models.push_back(buildHeatedWall(tank,findVolume,0.0,1.0,nIterations));
        setTemperature(models.back(),below ? Bottom : Left,hot);
        setUpTimeSolver(models.back(),8,timeStepSize);
        models.back().getTimeSolver().setTimeMarchApproximation(RTimeMarchApproximation(approximation));
        QString errorMessage;
        QVERIFY2(runAndReadLog(models.back(),errorMessage),errorMessage.toUtf8().constData());
    }
    double difference[2] = { 0.0, 0.0 };
    for (uint i=0;i<models[0].getNNodes();i++)
    {
        const double temperature = value(models[2],R_VARIABLE_TEMPERATURE,i);
        difference[0] = std::max(difference[0],std::abs(temperature - value(models[0],R_VARIABLE_TEMPERATURE,i)));
        difference[1] = std::max(difference[1],std::abs(temperature - value(models[1],R_VARIABLE_TEMPERATURE,i)));
    }
    qInfo("largest difference from one task %g K, from fewer iterations %g K, speed %g",difference[0],difference[1],findSpeed(models[2]));
    QCOMPARE_LT(difference[0],((timeStepSize > 100.0 && approximation == R_TIME_MARCH_BACKWARD) ? 0.005 : 0.03)*(hot - cold));
    QCOMPARE_LT(difference[1],0.001*(hot - cold));
}

void TestSolverFluidInterface::heatOfSolidAndFluidsIsKept_data()
{
    QTest::addColumn<bool>("inside");

    QTest::newRow("heated from below") << false;
    QTest::newRow("heated inside") << true;
}

//! Column of water falls along a solid bottom, which is heated. Nothing is lost, so the solid and both fluids
//! have all of the heat.
void TestSolverFluidInterface::heatOfSolidAndFluidsIsKept()
{
    QFETCH(bool,inside);

    // Conductivity is large, so that heat gets through elements in the short time of the fall.
    const double a = 0.06;
    const uint n = 6;
    const Tank tank = { 4*n, 3*n, a/n };
    RModel model = buildHeatedWall(tank,[a](double x, double y) { return (y < 0.5*a) ? 2u : ((x < a && y < 2.0*a) ? 0u : 1u); },gravity,1000.0,10);
    const double heatRate = 1.0e4; // [W]
    RBoundaryCondition condition(R_BOUNDARY_CONDITION_HEAT);
    condition.getComponent(condition.findComponentPosition(R_VARIABLE_HEAT)).add(0.0,heatRate);
    if (inside)
    {
        model.getVolume(2).addBoundaryCondition(condition);
    }
    else
    {
        model.getSurface(Bottom).addBoundaryCondition(condition);
    }
    const uint nSteps = 40;
    const double timeStepSize = 0.005;
    setUpTimeSolver(model,nSteps,timeStepSize);
    QString errorMessage;
    QVERIFY2(runAndReadLog(model,errorMessage),errorMessage.toUtf8().constData());

    // Solid has no volume fraction
    RRVector fraction(model.getNNodes());
    for (uint i=0;i<model.getNNodes();i++)
    {
        fraction[i] = 0.01 * value(model,R_VARIABLE_VOF,i);
    }
    RBVector fluidElements(model.getNElements(),false);
    for (uint i=0;i<2;i++)
    {
        for (uint j=0;j<model.getVolume(i).size();j++)
        {
            fluidElements[model.getVolume(i).get(j)] = true;
        }
    }
    RRVector sharpFraction;
    RFluidPair::findSharpFraction(model,fluidElements,fraction,sharpFraction);
    double heat[2] = { 0.0, 0.0 };
    double waterVolume = 0.0;
    double lowest = hot;
    double highest = cold;
    for (uint i=0;i<model.getNElements();i++)
    {
        const RElement &element = model.getElement(i);
        double volume = 0.0;
        if (!R_ELEMENT_TYPE_IS_VOLUME(element.getType()) || !element.findVolume(model.getNodes(),volume))
        {
            continue;
        }
        double mean = 0.0;
        for (uint j=0;j<element.size();j++)
        {
            const double temperature = value(model,R_VARIABLE_TEMPERATURE,element.getNodeId(j));
            mean += temperature / double(element.size());
            lowest = std::min(lowest,temperature);
            highest = std::max(highest,temperature);
        }
        if (fluidElements[i])
        {
            const RElementShapeDerivation derivation(element,model.getNodes(),R_PROBLEM_FLUID);
            const double share = RFluidPair::findShare(element,derivation,fraction,sharpFraction).volume;
            waterVolume += share * volume;
            heat[1] += volume * (share * 1000.0 * 4180.0 + (1.0 - share) * 1.2 * 1005.0) * (mean - cold);
        }
        else
        {
            heat[0] += volume * 2700.0 * 900.0 * (mean - cold);
        }
    }
    const double expected = heatRate * nSteps * timeStepSize;
    qInfo("solid has %g J, fluids have %g J, given %g J, volume of water %g, temperatures from %g to %g K",heat[0],heat[1],expected,waterVolume/(1.5*a*a*tank.h),lowest,highest);
    QCOMPARE_LT(std::abs(heat[0] + heat[1] - expected),0.02*expected);
}

QTEST_MAIN(TestSolverFluidInterface)

#include "tst_solver_fluid_interface.moc"
