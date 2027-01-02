#include <QTest>

#include <array>
#include <cmath>

#include "turbulent_flow_models.h"

namespace
{

constexpr double airDensity = 1.2;             // [kg/m^3]
constexpr double airCapacity = 1005.0;         // [J/(kg*K)]
constexpr double airConductivity = 0.026;      // [W/(m*K)]
//! The same as the default environment temperature, which surfaces carry.
constexpr double coldTemperature = 293.15;     // [K]
constexpr double hotTemperature = 320.0;       // [K]

//! Block of (nx,ny,nz) bricks. Surface 0 is the face Y = 0, surface 1 is the face X = 0 and
//! surface 2 is the face X = lx.
struct Block
{
    uint nx,ny,nz;
    double lx,ly,lz;

    uint node(uint i, uint j, uint k) const
    {
        return i + (this->nx+1)*(j + (this->ny+1)*k);
    }
};

RMaterialProperty property(RMaterialProperty::Type type, double value)
{
    RMaterialProperty materialProperty(type);
    materialProperty.clear();
    materialProperty.add(293.15,value);
    return materialProperty;
}

void setTemperature(RModel &model, uint surfaceID, double temperature)
{
    RBoundaryCondition bc(R_BOUNDARY_CONDITION_TEMPERATURE);
    bc.getComponent(bc.findComponentPosition(R_VARIABLE_TEMPERATURE)).add(0.0,temperature);
    model.getSurface(surfaceID).addBoundaryCondition(bc);
}

RModel buildBlock(const Block &block, double conductivity)
{
    RModel model;

    model.setNNodes((block.nx+1)*(block.ny+1)*(block.nz+1));
    for (uint k=0;k<=block.nz;k++)
    {
        for (uint j=0;j<=block.ny;j++)
        {
            for (uint i=0;i<=block.nx;i++)
            {
                model.getNode(block.node(i,j,k)).set(block.lx*double(i)/double(block.nx),
                                                     block.ly*double(j)/double(block.ny),
                                                     block.lz*double(k)/double(block.nz));
            }
        }
    }

    for (uint k=0;k<block.nz;k++)
    {
        for (uint j=0;j<block.ny;j++)
        {
            for (uint i=0;i<block.nx;i++)
            {
                TurbulentFlowModels::addHexahedron(model,{block.node(i,j,k),block.node(i+1,j,k),
                                                          block.node(i+1,j+1,k),block.node(i,j+1,k),
                                                          block.node(i,j,k+1),block.node(i+1,j,k+1),
                                                          block.node(i+1,j+1,k+1),block.node(i,j+1,k+1)});
            }
        }
    }
    for (uint k=0;k<block.nz;k++)
    {
        for (uint i=0;i<block.nx;i++)
        {
            TurbulentFlowModels::addQuad(model,0,block.node(i,0,k),block.node(i+1,0,k),block.node(i+1,0,k+1),block.node(i,0,k+1));
        }
    }
    for (uint s=0;s<2;s++)
    {
        const uint i = s*block.nx;
        for (uint k=0;k<block.nz;k++)
        {
            for (uint j=0;j<block.ny;j++)
            {
                TurbulentFlowModels::addQuad(model,1+s,block.node(i,j,k),block.node(i,j+1,k),block.node(i,j+1,k+1),block.node(i,j,k+1));
            }
        }
    }

    RMaterial air(RMaterial::Gas);
    air.setName("Air");
    air.add(property(RMaterialProperty::Density,airDensity));
    air.add(property(RMaterialProperty::DynamicViscosity,1.8e-5));
    air.add(property(RMaterialProperty::HeatCapacity,airCapacity));
    air.add(property(RMaterialProperty::ThermalConductivity,conductivity));
    model.getVolume(0).setName("Air");
    model.getVolume(0).setMaterial(air);

    RInitialCondition ic(R_INITIAL_CONDITION_TEMPERATURE);
    ic.getComponent(ic.findComponentPosition(R_VARIABLE_TEMPERATURE)).add(0.0,coldTemperature);
    model.getVolume(0).addInitialCondition(ic);

    RMatrixSolverConf &conf = model.getMatrixSolverConf(RMatrixSolverConf::GMRES);
    conf.setNInnerIterations(200);
    conf.setNOuterIterations(20);
    conf.setOutputFrequency(0);

    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_FLUID_HEAT));
    model.getTimeSolver().setEnabled(false);

    return model;
}

void setTransient(RModel &model, uint nTimeSteps, double timeStepSize)
{
    RTimeSolver &timeSolver = model.getTimeSolver();
    timeSolver.setEnabled(true);
    timeSolver.setTimeMarchApproximation(R_TIME_MARCH_BACKWARD);
    timeSolver.setTimes(RTimeSolver::findTimesVector(nTimeSteps,0.0,timeStepSize));
    timeSolver.setInputNTimeSteps(nTimeSteps);
    timeSolver.setInputStartTime(0.0);
    timeSolver.setInputTimeStepSize(timeStepSize);
    timeSolver.setOutputFrequency(0);
}

//! Flow along X with a disturbance changing from node to node, which makes it far from divergence free,
//! as the velocity computed on a coarse mesh is.
RR3Vector disturbedVelocity(uint nodeID, double speed, double disturbance)
{
    return RR3Vector(speed + disturbance * std::sin(1.7*double(nodeID)+0.3),
                     disturbance * std::cos(2.3*double(nodeID)+1.1),
                     disturbance * std::sin(3.1*double(nodeID)+2.0));
}

void setHeat(RModel &model, uint surfaceID, double heat)
{
    RBoundaryCondition bc(R_BOUNDARY_CONDITION_HEAT);
    bc.getComponent(bc.findComponentPosition(R_VARIABLE_HEAT)).add(0.0,heat);
    model.getSurface(surfaceID).addBoundaryCondition(bc);
}

//! Run the solver with prescribed velocity and return node temperatures. Radiative heat [W/m^2] is
//! set on given surface, as the radiation task would have stored it.
template <typename Velocity>
std::vector<double> solve(RModel &model, Velocity velocity, uint radiatedSurfaceID = 0, double radiativeHeat = 0.0)
{
    // Solver clears results on construction, velocity has to be set afterwards.
    RSolver solver(model,QString(),QString());

    RVariable &variable = model.getVariable(model.addVariable(R_VARIABLE_VELOCITY));
    variable.setApplyType(R_VARIABLE_APPLY_NODE);
    variable.resize(3,model.getNNodes());
    for (uint i=0;i<model.getNNodes();i++)
    {
        const RR3Vector v = velocity(i);
        for (uint j=0;j<3;j++)
        {
            variable.setValue(j,i,v[j]);
        }
    }

    if (radiativeHeat != 0.0)
    {
        RVariable &heat = model.getVariable(model.addVariable(R_VARIABLE_HEAT_RADIATION));
        heat.setApplyType(R_VARIABLE_APPLY_ELEMENT);
        heat.resize(1,model.getNElements());
        for (uint i=0;i<model.getNElements();i++)
        {
            heat.setValue(0,i,0.0);
        }
        const RSurface &rSurface = model.getSurface(radiatedSurfaceID);
        for (uint i=0;i<rSurface.size();i++)
        {
            heat.setValue(0,rSurface.get(i),radiativeHeat);
        }
    }

    solver.run();

    std::vector<double> temperature(model.getNNodes());
    const RVariable &result = model.getVariable(model.findVariable(R_VARIABLE_TEMPERATURE));
    for (uint i=0;i<model.getNNodes();i++)
    {
        temperature[i] = result.getValue(0,i);
    }
    return temperature;
}

} // namespace

class TestSolverFluidHeat : public QObject
{
    Q_OBJECT

private slots:

    void wallHeatTransfer_data();
    void wallHeatTransfer();
    void steadyInflowTemperatureIsKept();
    void transientAirFlowIsBounded_data();
    void transientAirFlowIsBounded();
    void transientBackflowIsBounded();
    void uniformTemperatureIsKept();
    void wallHeatIsConducted_data();
    void wallHeatIsConducted();
    void wallHeatIsStored();
    void buoyantFlowInCavity_data();
    void buoyantFlowInCavity();
    void densityFollowsTemperature();
};

void TestSolverFluidHeat::wallHeatTransfer_data()
{
    QTest::addColumn<double>("diffusivity");
    QTest::addColumn<double>("tolerance");

    // Thickness of the thermal layer at the end of the wall is about 4 and 2 elements.
    QTest::newRow("thick layer") << 1.0e-3 << 0.02;
    QTest::newRow("thin layer") << 1.0e-4 << 0.08;
}

//! Shear flow u = G*y along a hot wall. Heat carried by the flow has to agree with the solution of Leveque.
//! Stabilization which is too strong multiplies the heat transfer.
void TestSolverFluidHeat::wallHeatTransfer()
{
    QFETCH(double,diffusivity);
    QFETCH(double,tolerance);

    const double G = 10.0;  // [1/s]
    const double ca = airDensity * airCapacity;
    const double dT = 10.0; // [K]
    const Block block = {40,20,1,1.0,0.5,0.025};

    RModel model = buildBlock(block,diffusivity*ca);
    setTemperature(model,0,coldTemperature+dT);
    setTemperature(model,1,coldTemperature);

    const std::vector<double> temperature = solve(model,[&](uint i) { return RR3Vector(G*model.getNode(i).getY(),0.0,0.0); });

    const uint i = block.nx*9/10;
    const double dy = block.ly/double(block.ny);
    double heat = 0.0;
    for (uint j=0;j<block.ny;j++)
    {
        const double y0 = dy*double(j);
        const double y1 = y0 + dy;
        const double t0 = temperature[block.node(i,j,0)] - coldTemperature;
        const double t1 = temperature[block.node(i,j+1,0)] - coldTemperature;
        heat += ca*G*dy/6.0*(y0*(2.0*t0+t1) + y1*(t0+2.0*t1));
    }
    const double expected = 1.5 * diffusivity * ca * dT * std::cbrt(G/(9.0*diffusivity)) / std::tgamma(4.0/3.0) * std::pow(0.9,2.0/3.0);

    QVERIFY2(std::fabs(heat/expected - 1.0) < tolerance,
             qPrintable(QString("heat carried by the flow %1 W/m, expected %2 W/m").arg(heat).arg(expected)));
}

//! Insulated duct, the whole volume must reach the temperature of the inflow.
void TestSolverFluidHeat::steadyInflowTemperatureIsKept()
{
    const Block block = {12,6,6,2.0,1.0,1.0};

    RModel model = buildBlock(block,airConductivity);
    setTemperature(model,1,hotTemperature);

    const std::vector<double> temperature = solve(model,[](uint i) { return disturbedVelocity(i,1.0,0.3); });

    for (uint i=0;i<temperature.size();i++)
    {
        QVERIFY2(std::fabs(temperature[i] - hotTemperature) < 1.0e-3,
                 qPrintable(QString("node %1: %2 K, expected %3 K").arg(i).arg(temperature[i]).arg(hotTemperature)));
    }
}

void TestSolverFluidHeat::transientAirFlowIsBounded_data()
{
    QTest::addColumn<double>("timeStepSize");
    QTest::addColumn<uint>("nTimeSteps");

    QTest::newRow("short step") << 0.1 << 150u;
    QTest::newRow("long step") << 0.5 << 150u;
}

//! Hot air entering a duct filled with cold air. Temperature used to grow to millions of K, because
//! conductivity stood in place of thermal diffusivity in the Peclet number, which removed stabilization.
void TestSolverFluidHeat::transientAirFlowIsBounded()
{
    QFETCH(double,timeStepSize);
    QFETCH(uint,nTimeSteps);

    const Block block = {12,6,6,2.0,1.0,1.0};
    const double range = hotTemperature - coldTemperature;

    RModel model = buildBlock(block,airConductivity);
    setTemperature(model,1,hotTemperature);
    setTransient(model,nTimeSteps,timeStepSize);

    const std::vector<double> temperature = solve(model,[&](uint i)
    {
        // Air is still at the walls.
        const uint j = (i / (block.nx+1)) % (block.ny+1);
        const uint k = i / ((block.nx+1)*(block.ny+1));
        if (j == 0 || j == block.ny || k == 0 || k == block.nz)
        {
            return RR3Vector(0.0,0.0,0.0);
        }
        return disturbedVelocity(i,1.0,1.0);
    });

    for (uint i=0;i<temperature.size();i++)
    {
        QVERIFY2(temperature[i] > coldTemperature - range && temperature[i] < hotTemperature + range,
                 qPrintable(QString("node %1: %2 K").arg(i).arg(temperature[i])));
    }
}

//! Flow entering through a boundary without prescribed temperature must not make it grow.
void TestSolverFluidHeat::transientBackflowIsBounded()
{
    const Block block = {12,6,6,2.0,1.0,1.0};
    const double range = hotTemperature - coldTemperature;

    RModel model = buildBlock(block,airConductivity);
    setTemperature(model,1,hotTemperature);
    setTransient(model,150,0.1);

    // Flow returns in the upper half of the duct.
    const std::vector<double> temperature = solve(model,[&](uint i)
    {
        return disturbedVelocity(i,1.0 - 1.5*model.getNode(i).getY(),0.3);
    });

    for (uint i=0;i<temperature.size();i++)
    {
        QVERIFY2(temperature[i] > coldTemperature - 0.5*range && temperature[i] < hotTemperature + 0.5*range,
                 qPrintable(QString("node %1: %2 K").arg(i).arg(temperature[i])));
    }
}

//! Without a source and with the inflow at the initial temperature nothing may change.
void TestSolverFluidHeat::uniformTemperatureIsKept()
{
    const Block block = {8,4,4,2.0,1.0,1.0};

    RModel model = buildBlock(block,airConductivity);
    setTemperature(model,1,coldTemperature);
    setTransient(model,50,0.1);

    const std::vector<double> temperature = solve(model,[](uint i) { return disturbedVelocity(i,0.2,1.0); });

    for (uint i=0;i<temperature.size();i++)
    {
        QVERIFY2(std::fabs(temperature[i] - coldTemperature) < 1.0e-4,
                 qPrintable(QString("node %1: %2 K, expected %3 K").arg(i).arg(temperature[i],0,'g',12).arg(coldTemperature)));
    }
}

void TestSolverFluidHeat::wallHeatIsConducted_data()
{
    QTest::addColumn<bool>("radiation");

    QTest::newRow("heat") << false;
    QTest::newRow("radiation") << true;
}

//! Still fluid heated from one side, q = k * dT / L. Heat of a surface used to be taken as a source in the
//! volume, and most of it was lost.
void TestSolverFluidHeat::wallHeatIsConducted()
{
    QFETCH(bool,radiation);

    const Block block = {8,2,2,2.0,0.5,0.5};
    const double flux = 0.2;  // [W/m^2]

    RModel model = buildBlock(block,airConductivity);
    setTemperature(model,2,coldTemperature);
    if (!radiation)
    {
        setHeat(model,1,flux*block.ly*block.lz);
    }
    const std::vector<double> temperature = solve(model,[](uint) { return RR3Vector(0.0,0.0,0.0); },1,radiation ? flux : 0.0);

    for (uint i=0;i<=block.nx;i++)
    {
        const double expected = coldTemperature + flux*block.lx/airConductivity * double(block.nx-i)/double(block.nx);
        const double computed = temperature[block.node(i,1,1)];
        QVERIFY2(std::fabs(computed - expected) < 1.0e-4,qPrintable(QString("%1 K, expected %2 K").arg(computed,0,'g',10).arg(expected,0,'g',10)));
    }
}

//! Closed volume of still fluid keeps all of the heat it was given.
void TestSolverFluidHeat::wallHeatIsStored()
{
    const Block block = {8,2,2,2.0,0.5,0.5};
    const double heat = 5.0;  // [W]
    const double time = 10.0; // [s]

    RModel model = buildBlock(block,airConductivity);
    setHeat(model,1,heat);
    setTransient(model,20,time/20.0);
    const std::vector<double> temperature = solve(model,[](uint) { return RR3Vector(0.0,0.0,0.0); });

    double energy = 0.0;
    for (uint i=0;i<model.getVolume(0).size();i++)
    {
        const RElement &rElement = model.getElement(model.getVolume(0).get(i));
        double volume = 0.0;
        rElement.findVolume(model.getNodes(),volume);
        for (uint j=0;j<rElement.size();j++)
        {
            energy += airDensity*airCapacity*volume * (temperature[rElement.getNodeId(j)] - coldTemperature) / double(rElement.size());
        }
    }
    QVERIFY2(std::fabs(energy - heat*time) < 1.0e-3*heat*time,qPrintable(QString("%1 J, expected %2 J").arg(energy).arg(heat*time)));
}

//! Square cavity with walls, one element thick. Density changes linearly by the given share between both
//! temperatures. Surfaces 3 and 4 are the top and the sides, pressure is given at a corner of the bottom.
static RModel buildCavity(uint n, double viscosity, double g, double densityChange)
{
    const Block block = {n,n,1,1.0,1.0,1.0/double(n)};
    RModel model = buildBlock(block,1.0);
    for (uint i=0;i<n;i++)
    {
        TurbulentFlowModels::addQuad(model,3,block.node(i,n,0),block.node(i,n,1),block.node(i+1,n,1),block.node(i+1,n,0));
        for (uint j=0;j<n;j++)
        {
            for (uint k=0;k<2;k++)
            {
                TurbulentFlowModels::addQuad(model,4,block.node(i,j,k),block.node(i+1,j,k),block.node(i+1,j+1,k),block.node(i,j+1,k));
            }
        }
    }
    RElement point(R_ELEMENT_POINT);
    point.setNodeId(0,block.node(0,0,0));
    model.addElement(point,true,0);

    RMaterial material(RMaterial::Liquid);
    RMaterialProperty density(RMaterialProperty::Density);
    density.clear();
    density.add(coldTemperature,1.0 + 0.5*densityChange);
    density.add(hotTemperature,1.0 - 0.5*densityChange);
    material.add(density);
    material.add(property(RMaterialProperty::DynamicViscosity,viscosity));
    material.add(property(RMaterialProperty::HeatCapacity,1.0));
    material.add(property(RMaterialProperty::ThermalConductivity,1.0));
    model.getVolume(0).setMaterial(material);

    for (uint i=0;i<model.getNSurfaces();i++)
    {
        model.getSurface(i).addBoundaryCondition(RBoundaryCondition((i == 4) ? R_BOUNDARY_CONDITION_WALL_FRICTIONLESS : R_BOUNDARY_CONDITION_WALL));
    }
    RBoundaryCondition pressure(R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT);
    pressure.getComponent(pressure.findComponentPosition(R_VARIABLE_PRESSURE)).add(0.0,0.0);
    model.getPoint(0).addBoundaryCondition(pressure);

    REnvironmentCondition gravity(R_ENVIRONMENT_CONDITION_G_ACCELERATION);
    for (uint i=0;i<gravity.size();i++)
    {
        RConditionComponent &component = gravity.getComponent(i);
        while (component.size() > 0)
        {
            component.remove(uint(0));
        }
        component.add(0.0,(component.getType() == R_VARIABLE_G_ACCELERATION_Y) ? -g : 0.0);
    }
    model.getVolume(0).addEnvironmentCondition(gravity);

    RProblemTaskItem taskTree;
    taskTree.setNIterations(100);
    taskTree.setCvgValue(1.0e-4);
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID));
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID_HEAT));
    model.setProblemTaskTree(taskTree);
    return model;
}

void TestSolverFluidHeat::buoyantFlowInCavity_data()
{
    QTest::addColumn<double>("rayleigh");
    QTest::addColumn<double>("expectedU");
    QTest::addColumn<double>("expectedV");
    QTest::addColumn<double>("expectedHeat");

    // G. de Vahl Davis, Natural convection of air in a square cavity: a bench mark numerical solution, 1983
    QTest::newRow("Ra 1000") << 1.0e3 << 3.649 << 3.697 << 1.118;
    QTest::newRow("Ra 10000") << 1.0e4 << 16.178 << 19.617 << 2.243;
}

//! Flow in a cavity between a hot and a cold wall is driven only by density, which depends on temperature.
void TestSolverFluidHeat::buoyantFlowInCavity()
{
    QFETCH(double,rayleigh);
    QFETCH(double,expectedU);
    QFETCH(double,expectedV);
    QFETCH(double,expectedHeat);

    const uint n = 20;
    const double prandtl = 0.71;
    const double densityChange = 0.01;
    RModel model = buildCavity(n,prandtl,rayleigh*prandtl/densityChange,densityChange);
    setTemperature(model,1,hotTemperature);
    setTemperature(model,2,coldTemperature);

    QString errorMessage;
    QVERIFY2(TurbulentFlowModels::runSolver(model,errorMessage),qPrintable(errorMessage));

    using TurbulentFlowModels::value;
    const Block block = {n,n,1,1.0,1.0,1.0/double(n)};
    double u = 0.0;
    double v = 0.0;
    double heat = 0.0;
    for (uint i=0;i<=n;i++)
    {
        const uint middle = block.node(n/2,i,0);
        u = std::max(u,value(model,R_VARIABLE_VELOCITY,middle,0));
        v = std::max(v,value(model,R_VARIABLE_VELOCITY,block.node(i,n/2,0),1));
        const double gradient = (value(model,R_VARIABLE_TEMPERATURE,middle+1) - value(model,R_VARIABLE_TEMPERATURE,middle-1)) * 0.5 * n;
        const double flux = value(model,R_VARIABLE_VELOCITY,middle,0) * (value(model,R_VARIABLE_TEMPERATURE,middle) - coldTemperature) - gradient;
        heat += ((i == 0 || i == n) ? 0.5 : 1.0) * flux / (n * (hotTemperature - coldTemperature));
    }
    qInfo("largest velocity %g along X, %g along Y, heat %g, published %g, %g, %g",u,v,heat,expectedU,expectedV,expectedHeat);
    QCOMPARE_LT(std::fabs(u - expectedU),0.05*expectedU);
    QCOMPARE_LT(std::fabs(v - expectedV),0.05*expectedV);
    QCOMPARE_LT(std::fabs(heat - expectedHeat),0.05*expectedHeat);
}

//! Pressure at the top of a column depends on density. A restarted analysis must not start with the cold one.
void TestSolverFluidHeat::densityFollowsTemperature()
{
    const double g = 10.0;
    const double densityChange = 0.2;
    RModel model = buildCavity(4,1.0,g,densityChange);
    for (uint i : { 1u, 2u })
    {
        setTemperature(model,i,hotTemperature);
    }
    setTransient(model,40,0.1);
    RProblemTaskItem taskTree = model.getProblemTaskTree();
    taskTree.setNIterations(1);
    model.setProblemTaskTree(taskTree);

    const Block block = {4,4,1,1.0,1.0,0.25};
    const double expected = -g * (1.0 - 0.5*densityChange);
    QString errorMessage;
    for (bool restart : { false, true })
    {
        model.getProblemSetup().setRestart(restart);
        if (restart)
        {
            setTransient(model,1,0.1);
        }
        QVERIFY2(TurbulentFlowModels::runSolver(model,errorMessage),qPrintable(errorMessage));
        const double pressure = TurbulentFlowModels::value(model,R_VARIABLE_PRESSURE,block.node(2,4,0));
        qInfo("pressure %g, expected %g",pressure,expected);
        QCOMPARE_LT(std::fabs(pressure - expected),0.01*std::fabs(expected));
    }
}

QTEST_APPLESS_MAIN(TestSolverFluidHeat)

#include "tst_solver_fluid_heat.moc"
