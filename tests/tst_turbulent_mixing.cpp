#include <QTemporaryDir>
#include <QTest>

#include <cmath>

#include "rsolverfluid.h"
#include "rturbulentmixing.h"
#include "turbulent_flow_models.h"

using namespace TurbulentFlowModels;

namespace
{

constexpr double inflowTemperature = 293.15;  // [K]
constexpr double wallTemperature = 303.15;    // [K]
constexpr double heatCapacity = 1005.0;       // [J/(kg*K)]
constexpr double hydraulicDiameter = 4.0 * height;

RMaterialProperty property(RMaterialProperty::Type type, double value)
{
    RMaterialProperty materialProperty(type);
    materialProperty.clear();
    materialProperty.add(293.15,value);
    return materialProperty;
}

//! Add temperature of inflow and wall to the channel.
void setUpHeat(RModel &model, double prandtlNumber)
{
    RMaterial material(model.getVolume(0).getMaterial());
    material.add(property(RMaterialProperty::HeatCapacity,heatCapacity));
    material.add(property(RMaterialProperty::ThermalConductivity,viscosity*heatCapacity/prandtlNumber));
    model.getVolume(0).setMaterial(material);

    for (uint i=0;i<2;i++)
    {
        RBoundaryCondition bc(R_BOUNDARY_CONDITION_TEMPERATURE);
        bc.getComponent(bc.findComponentPosition(R_VARIABLE_TEMPERATURE)).add(0.0,i == 0 ? inflowTemperature : wallTemperature);
        model.getSurface(2*i).addBoundaryCondition(bc);
    }
}

//! Nusselt number of developed flow from the decay of temperature difference between two cross sections.
//! Sherwood number of contaminants is found in the same way.
double findNusseltNumber(const RModel &model, const Channel &c, double prandtlNumber, uint i1, uint i2,
                         RVariableType variableType = R_VARIABLE_TEMPERATURE, double wallValue = wallTemperature)
{
    double difference[2];
    double flow = 0.0;
    for (uint s=0;s<2;s++)
    {
        double heat = 0.0;
        flow = 0.0;
        for (uint j=0;j<=c.ny;j++)
        {
            const uint nodeID = c.node(s == 0 ? i1 : i2,j,0);
            const double weight = height/double(c.ny) * ((j == 0 || j == c.ny) ? 0.5 : 1.0);
            const double u = value(model,R_VARIABLE_VELOCITY,nodeID);
            flow += weight * u;
            heat += weight * u * (wallValue - value(model,variableType,nodeID));
        }
        difference[s] = heat / flow;
    }
    const double length = c.length*double(i2-i1)/double(c.nx);
    const double coefficient = density * heatCapacity * flow * std::log(difference[0]/difference[1]) / length;
    return coefficient * hydraulicDiameter * prandtlNumber / (viscosity * heatCapacity);
}

//! Correlation of Gnielinski for fully turbulent flow.
double findGnielinski(double speed, double prandtlNumber)
{
    const double re = density * speed * hydraulicDiameter / viscosity;
    const double f = std::pow(0.79*std::log(re) - 1.64,-2) / 8.0;
    return f * (re - 1000.0) * prandtlNumber / (1.0 + 12.7*std::sqrt(f)*(std::pow(prandtlNumber,2.0/3.0) - 1.0));
}

//! Shift nodes inside of the channel, edges of elements are not parallel to the wall then.
void makeIrregular(RModel &model, const Channel &c)
{
    uint state = 1;
    auto random = [&state]() { state = state*1664525u + 1013904223u; return 0.3 * (2.0*double(state >> 8)/double(1u << 24) - 1.0); };
    for (uint j=1;j<c.ny;j++)
    {
        for (uint i=1;i<c.nx;i++)
        {
            const double dx = random() * c.length/double(c.nx);
            const double dy = random() * height/double(c.ny);
            for (uint k=0;k<2;k++)
            {
                RNode &rNode = model.getNode(c.node(i,j,k));
                rNode.set(rNode.getX()+dx,rNode.getY()+dy,rNode.getZ());
            }
        }
    }
}

//! Logarithmic velocity profile and turbulent viscosity which belongs to it, as the flow task would have
//! stored them.
void prescribeTurbulentFlow(RModel &model, const Channel &c)
{
    // Skin friction by Dean
    const double re = 2.0 * density * c.speed * height / viscosity;
    const double uTau = c.speed * std::sqrt(0.5 * 0.073 * std::pow(re,-0.25));
    auto findYPlus = [&](double y) { return density * uTau * y / viscosity; };
    auto findUPlus = [&](double y) { return std::log(findYPlus(y))/0.41 + 5.0; };

    // Adding a variable can move the others in memory
    const uint velocityPosition = model.addVariable(R_VARIABLE_VELOCITY);
    const uint yPlusPosition = model.addVariable(R_VARIABLE_Y_PLUS);
    const uint viscosityPosition = model.addVariable(R_VARIABLE_TURBULENT_VISCOSITY);

    RVariable &velocity = model.getVariable(velocityPosition);
    velocity.setApplyType(R_VARIABLE_APPLY_NODE);
    velocity.resize(3,model.getNNodes());
    RVariable &yPlus = model.getVariable(yPlusPosition);
    yPlus.setApplyType(R_VARIABLE_APPLY_NODE);
    yPlus.resize(1,model.getNNodes());
    for (uint i=0;i<model.getNNodes();i++)
    {
        const double y = position(model,i)[1];
        const bool wall = (y < 1.0e-9);
        velocity.setValue(0,i,wall ? 0.0 : uTau * findUPlus(y));
        velocity.setValue(1,i,0.0);
        velocity.setValue(2,i,0.0);
        yPlus.setValue(0,i,wall ? findYPlus(height/double(c.ny)) : 0.0);
    }

    RVariable &turbulentViscosity = model.getVariable(viscosityPosition);
    turbulentViscosity.setApplyType(R_VARIABLE_APPLY_ELEMENT);
    turbulentViscosity.resize(1,model.getNElements());
    for (uint i=0;i<model.getNElements();i++)
    {
        const RElement &rElement = model.getElement(i);
        double y = 0.0;
        double yOff = 0.0;
        uint nOff = 0;
        for (uint j=0;j<rElement.size();j++)
        {
            const double yj = position(model,rElement.getNodeId(j))[1];
            y += yj / double(rElement.size());
            if (yj > 1.0e-9)
            {
                yOff += yj;
                nOff++;
            }
        }
        double mut = 0.0;
        if (nOff == rElement.size())
        {
            mut = density * 0.41 * uTau * y * (1.0 - y/height);
        }
        else if (nOff > 0)
        {
            yOff /= double(nOff);
            mut = viscosity * (findYPlus(yOff) / findUPlus(yOff) - 1.0);
        }
        turbulentViscosity.setValue(0,i,mut);
    }
}

} // namespace

class TestTurbulentMixing : public QObject
{
    Q_OBJECT

private slots:

    void wallDistanceFromViscosity();
    void wallLaw();
    void developedChannel_data();
    void developedChannel();
    void developedChannelContaminant_data();
    void developedChannelContaminant();
    void computedChannel_data();
    void computedChannel();
    void laminarChannel();
    void heatedWall_data();
    void heatedWall();
    void radiatingWall();
};

//! It has to be the inverse of the law of the wall used by the flow.
void TestTurbulentMixing::wallDistanceFromViscosity()
{
    for (double wallReynolds : {10.0, 1.0e3, 1.0e5, 1.0e8})
    {
        double uPlus = 0.0;
        double yPlus = 0.0;
        RSolverFluid::findWallLaw(wallReynolds,uPlus,yPlus);
        const double found = RSolverFluid::findYPlus(yPlus/uPlus);
        // In the sublayer the ratio is almost one, whatever the distance is.
        QVERIFY2(std::fabs(found - yPlus) < 1.0e-4*yPlus,qPrintable(QString("y+ %1, expected %2").arg(found).arg(yPlus)));
    }
    QCOMPARE(RSolverFluid::findYPlus(1.0),0.0);
}

void TestTurbulentMixing::wallLaw()
{
    for (double prandtlNumber : {0.7, 7.0, 100.0})
    {
        // Conduction only next to the wall
        QVERIFY(std::fabs(RTurbulentMixing::findWallConductivity(0.1/prandtlNumber,prandtlNumber,2.0).total - 2.0) < 1.0e-3);
        QCOMPARE(RTurbulentMixing::findWallConductivity(0.0,prandtlNumber,2.0).total,2.0);
        QCOMPARE(RTurbulentMixing::findWallConductivity(0.0,prandtlNumber,2.0).element,2.0);
        // Resistances of both parts add up to the whole layer
        for (double yPlus : {1.0e-3, 1.0, 10.0, 50.0, 1.0e4})
        {
            const RTurbulentMixing::WallConductivity k = RTurbulentMixing::findWallConductivity(yPlus,prandtlNumber,2.0);
            QVERIFY(std::fabs(1.0/k.surface + 1.0/k.element - 1.0/k.total) < 1.0e-9/k.total);
            QVERIFY(k.total > 1.999 && k.surface >= k.total && k.element >= k.total);
        }
        // Slope of the logarithmic layer
        const double slope = (RTurbulentMixing::findWallLaw(2.0e4,prandtlNumber) - RTurbulentMixing::findWallLaw(2.0e3,prandtlNumber)) / std::log(10.0);
        QVERIFY(std::fabs(slope - 2.12) < 0.05);
    }
}

void TestTurbulentMixing::developedChannel_data()
{
    QTest::addColumn<double>("prandtlNumber");
    QTest::addColumn<uint>("ny");
    QTest::addColumn<bool>("irregular");

    QTest::newRow("air, 10 elements") << 0.7 << 10u << false;
    QTest::newRow("water, 10 elements") << 7.0 << 10u << false;
    // Heat transfer used to be several times higher when nodes of the wall were held at its temperature.
    QTest::newRow("air, 5 irregular elements") << 0.7 << 5u << true;
    QTest::newRow("air, 10 irregular elements") << 0.7 << 10u << true;
    QTest::newRow("water, 10 irregular elements") << 7.0 << 10u << true;
}

//! Heat transfer to a flow with prescribed profiles.
void TestTurbulentMixing::developedChannel()
{
    QFETCH(double,prandtlNumber);
    QFETCH(uint,ny);
    QFETCH(bool,irregular);

    const Channel c{40*ny,ny,40.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,1);
    if (irregular)
    {
        makeIrregular(model,c);
    }
    setUpHeat(model,prandtlNumber);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_FLUID_HEAT));

    // Solver clears results on construction
    RSolver solver(model,QString(),QString());
    prescribeTurbulentFlow(model,c);
    solver.run();

    const double computed = findNusseltNumber(model,c,prandtlNumber,c.nx/2,c.nx*9/10);
    const double expected = findGnielinski(c.speed,prandtlNumber);
    // Correlation itself is accurate to about 10 %. The prescribed profiles give 4*ReTau*Pr/T+, which is
    // above it for air.
    QVERIFY2(std::fabs(computed - expected) < 0.2*expected,qPrintable(QString("Nu %1, expected %2").arg(computed).arg(expected)));

    // Results show the wall at its temperature
    QCOMPARE(value(model,R_VARIABLE_TEMPERATURE,c.node(c.nx/2,0,0)),wallTemperature);
}

//! Contaminant released from a wall with prescribed concentration, by the analogy with heat transfer.
void TestTurbulentMixing::developedChannelContaminant_data()
{
    QTest::addColumn<bool>("massTransfer");
    QTest::addColumn<bool>("irregular");

    QTest::newRow("concentration") << false << false;
    QTest::newRow("concentration, irregular") << false << true;
    // Released through a surface layer with a transfer coefficient
    QTest::newRow("mass transfer, irregular") << true << true;
}

void TestTurbulentMixing::developedChannelContaminant()
{
    QFETCH(bool,massTransfer);
    QFETCH(bool,irregular);

    const double schmidtNumber = 0.7;
    const double diffusion = viscosity/(density*schmidtNumber);
    const Channel c{400,10,40.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,1);
    if (irregular)
    {
        makeIrregular(model,c);
    }

    RBoundaryCondition inflow(R_BOUNDARY_CONDITION_PARTICLE_CONCENTRATION);
    inflow.getComponent(inflow.findComponentPosition(R_VARIABLE_PARTICLE_CONCENTRATION)).add(0.0,0.0);
    RBoundaryCondition wall(massTransfer ? R_BOUNDARY_CONDITION_PARTICLE_MASS_TRANSFER : R_BOUNDARY_CONDITION_PARTICLE_CONCENTRATION);
    // Same resistance as the expected one of the flow
    const double expected = findGnielinski(c.speed,schmidtNumber);
    const double beta = expected * diffusion / hydraulicDiameter;
    if (massTransfer)
    {
        wall.getComponent(wall.findComponentPosition(R_VARIABLE_PARTICLE_MASS_TRANSFER_COEFFICIENT)).add(0.0,beta);
        wall.getComponent(wall.findComponentPosition(R_VARIABLE_PARTICLE_AMBIENT_CONCENTRATION)).add(0.0,1.0);
    }
    else
    {
        wall.getComponent(wall.findComponentPosition(R_VARIABLE_PARTICLE_CONCENTRATION)).add(0.0,1.0);
    }
    model.getSurface(0).addBoundaryCondition(inflow);
    model.getSurface(2).addBoundaryCondition(wall);
    model.getProblemSetup().getParticleSetup().setDiffusionCoefficient(diffusion);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_FLUID_PARTICLE));

    RSolver solver(model,QString(),QString());
    prescribeTurbulentFlow(model,c);
    solver.run();

    double computed = findNusseltNumber(model,c,schmidtNumber,c.nx/2,c.nx*9/10,R_VARIABLE_PARTICLE_CONCENTRATION,1.0);
    const double wallConcentration = value(model,R_VARIABLE_PARTICLE_CONCENTRATION,c.node(c.nx/2,0,0));
    if (massTransfer)
    {
        // Results show concentration of the surface, about half way between the fluid and the ambient
        QVERIFY2(wallConcentration > 0.4 && wallConcentration < 0.7,qPrintable(QString::number(wallConcentration)));
        computed = 1.0 / (1.0/computed - diffusion/(hydraulicDiameter*beta));
    }
    else
    {
        QCOMPARE(wallConcentration,1.0);
    }
    // First order upwinding of the contaminant solver adds to the mixing. With nodes of the wall held at
    // its concentration the number would be several times higher.
    QVERIFY2(computed > 0.9*expected && computed < 1.7*expected,qPrintable(QString("Sh %1, expected %2").arg(computed).arg(expected)));
}

void TestTurbulentMixing::computedChannel_data()
{
    QTest::addColumn<int>("turbulenceModel");
    QTest::addColumn<double>("prandtlNumber");
    QTest::addColumn<double>("lowest");
    QTest::addColumn<double>("highest");

    // Ratio to the correlation. Zero-equation model overestimates friction, and heat transfer with it.
    QTest::newRow("zero-equation, air") << int(R_TURBULENCE_MODEL_ZERO_EQUATION) << 0.7 << 1.0 << 1.6;
    QTest::newRow("k-epsilon, air") << int(R_TURBULENCE_MODEL_K_EPSILON) << 0.7 << 0.9 << 1.15;
    QTest::newRow("k-epsilon, water") << int(R_TURBULENCE_MODEL_K_EPSILON) << 7.0 << 0.9 << 1.15;
}

void TestTurbulentMixing::computedChannel()
{
    QFETCH(int,turbulenceModel);
    QFETCH(double,prandtlNumber);
    QFETCH(double,lowest);
    QFETCH(double,highest);

    const Channel c{20,5,80.0,1.0};
    RModel model = buildChannel(c,RTurbulenceModel(turbulenceModel),100);
    setUpHeat(model,prandtlNumber);
    RProblemTaskItem taskTree;
    taskTree.setNIterations(100);
    taskTree.setCvgValue(1.0e-4);
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID));
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID_HEAT));
    model.setProblemTaskTree(taskTree);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));

    const double computed = findNusseltNumber(model,c,prandtlNumber,c.nx/2,c.nx*9/10);
    const double expected = findGnielinski(c.speed,prandtlNumber);
    QVERIFY2(computed > lowest*expected && computed < highest*expected,
             qPrintable(QString("Nu %1, correlation %2").arg(computed).arg(expected)));
}

//! Without results of a turbulence model nothing is added. Developed laminar flow between plates of constant
//! temperature has Nu = 7.54.
void TestTurbulentMixing::laminarChannel()
{
    // Temperature difference decays fast, elements have to be short along the flow.
    const Channel c{80,10,20.0,1.0};
    const double mu = 0.06;
    const double prandtlNumber = 0.7 * viscosity / mu;
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,1,mu);
    setUpHeat(model,prandtlNumber);
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_FLUID_HEAT));

    // Solver clears results on construction
    RSolver solver(model,QString(),QString());
    RVariable &velocity = model.getVariable(model.addVariable(R_VARIABLE_VELOCITY));
    velocity.setApplyType(R_VARIABLE_APPLY_NODE);
    velocity.resize(3,model.getNNodes());
    for (uint i=0;i<model.getNNodes();i++)
    {
        const double y = position(model,i)[1] / height;
        velocity.setValue(0,i,1.5 * c.speed * y * (2.0 - y));
        velocity.setValue(1,i,0.0);
        velocity.setValue(2,i,0.0);
    }
    solver.run();

    const double computed = findNusseltNumber(model,c,prandtlNumber,c.nx/2,c.nx*9/10);
    QVERIFY2(std::fabs(computed - 7.54) < 0.03*7.54,qPrintable(QString("Nu %1, expected 7.54").arg(computed)));
}

void TestTurbulentMixing::heatedWall_data()
{
    QTest::addColumn<bool>("turbulent");
    QTest::addColumn<bool>("irregular");
    QTest::addColumn<bool>("radiation");

    QTest::newRow("laminar") << false << false << false;
    QTest::newRow("turbulent") << true << false << false;
    QTest::newRow("turbulent, irregular") << true << true << false;
    QTest::newRow("turbulent, radiation") << true << false << true;
}

//! Temperature of a wall which gives a known heat flux to the flow.
void TestTurbulentMixing::heatedWall()
{
    QFETCH(bool,turbulent);
    QFETCH(bool,irregular);
    QFETCH(bool,radiation);

    const Channel c{turbulent ? 400u : 80u,10,turbulent ? 40.0 : 20.0,1.0};
    const double mu = turbulent ? viscosity : 0.06;
    const double prandtlNumber = 0.7;
    const double flux = 10.0;  // [W/m^2]

    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,1,mu);
    if (irregular)
    {
        makeIrregular(model,c);
    }
    setUpHeat(model,prandtlNumber * viscosity / mu);
    RSurface &rWall = model.getSurface(2);
    for (uint i=rWall.getNBoundaryConditions();i>0;i--)
    {
        if (rWall.getBoundaryCondition(i-1).getType() == R_BOUNDARY_CONDITION_TEMPERATURE)
        {
            rWall.removeBoundaryCondition(i-1);
        }
    }
    if (!radiation)
    {
        double area = 0.0;
        for (uint i=0;i<rWall.size();i++)
        {
            double elementArea = 0.0;
            QVERIFY(model.getElement(rWall.get(i)).findArea(model.getNodes(),elementArea));
            area += elementArea;
        }
        RBoundaryCondition bc(R_BOUNDARY_CONDITION_HEAT);
        bc.getComponent(bc.findComponentPosition(R_VARIABLE_HEAT)).add(0.0,flux*area);
        rWall.addBoundaryCondition(bc);
    }
    model.setProblemTaskTree(RProblemTaskItem(R_PROBLEM_FLUID_HEAT));

    // Solver clears results on construction
    RSolver solver(model,QString(),QString());
    if (turbulent)
    {
        prescribeTurbulentFlow(model,c);
    }
    else
    {
        RVariable &velocity = model.getVariable(model.addVariable(R_VARIABLE_VELOCITY));
        velocity.setApplyType(R_VARIABLE_APPLY_NODE);
        velocity.resize(3,model.getNNodes());
        for (uint i=0;i<model.getNNodes();i++)
        {
            const double y = position(model,i)[1] / height;
            velocity.setValue(0,i,1.5 * c.speed * y * (2.0 - y));
            velocity.setValue(1,i,0.0);
            velocity.setValue(2,i,0.0);
        }
    }
    if (radiation)
    {
        RVariable &heat = model.getVariable(model.addVariable(R_VARIABLE_HEAT_RADIATION));
        heat.setApplyType(R_VARIABLE_APPLY_ELEMENT);
        heat.resize(1,model.getNElements());
        for (uint i=0;i<model.getNElements();i++)
        {
            heat.setValue(0,i,0.0);
        }
        for (uint i=0;i<model.getSurface(2).size();i++)
        {
            heat.setValue(0,model.getSurface(2).get(i),flux);
        }
    }
    solver.run();

    // Mean over sections, node temperatures of an irregular mesh scatter
    double bulk = 0.0;
    double wall = 0.0;
    double difference = 0.0;
    double law = 0.0;
    double rise = 0.0;
    uint n = 0;
    const double re = 2.0 * density * c.speed * height / viscosity;
    const double uTau = c.speed * std::sqrt(0.5 * 0.073 * std::pow(re,-0.25));
    for (uint i=c.nx/2;i<=c.nx*9/10;i++)
    {
        double flow = 0.0;
        double heat = 0.0;
        for (uint j=0;j<c.ny;j++)
        {
            const double y1 = position(model,c.node(i,j,0))[1];
            const double y2 = position(model,c.node(i,j+1,0))[1];
            const double u1 = value(model,R_VARIABLE_VELOCITY,c.node(i,j,0));
            const double u2 = value(model,R_VARIABLE_VELOCITY,c.node(i,j+1,0));
            // Wall temperature does not belong to the fluid, its velocity is zero
            const double t1 = value(model,R_VARIABLE_TEMPERATURE,c.node(i,(turbulent && j == 0) ? 1 : j,0));
            const double t2 = value(model,R_VARIABLE_TEMPERATURE,c.node(i,j+1,0));
            flow += (y2-y1) * 0.5*(u1+u2);
            heat += (y2-y1) * (2.0*u1*t1 + 2.0*u2*t2 + u1*t2 + u2*t1) / 6.0;
        }
        const double y = position(model,c.node(i,1,0))[1];
        const double wallValue = value(model,R_VARIABLE_TEMPERATURE,c.node(i,0,0));
        bulk += heat/flow;
        wall += wallValue;
        difference += wallValue - value(model,R_VARIABLE_TEMPERATURE,c.node(i,1,0));
        law += flux * RTurbulentMixing::findWallLaw(density*uTau*y/viscosity,prandtlNumber) / (density*heatCapacity*uTau);
        rise += flux * position(model,c.node(i,0,0))[0] / (density*heatCapacity*flow);
        n++;
    }
    bulk = bulk/double(n) - inflowTemperature;
    wall = wall/double(n) - inflowTemperature;
    rise /= double(n);

    // All of the heat is carried by the flow
    QVERIFY2(std::fabs(bulk - rise) < 0.1*rise,qPrintable(QString("rise %1 K, expected %2 K").arg(bulk).arg(rise)));

    if (turbulent)
    {
        QVERIFY2(std::fabs(difference - law) < 0.05*law,qPrintable(QString("difference %1 K, law of the wall %2 K").arg(difference/double(n)).arg(law/double(n))));
    }
    else
    {
        const double nusseltNumber = flux / (wall - bulk) * hydraulicDiameter / (mu * heatCapacity / prandtlNumber);
        QVERIFY2(std::fabs(nusseltNumber - 8.235) < 0.03*8.235,qPrintable(QString("Nu %1, expected 8.235").arg(nusseltNumber)));
    }
}

//! Wall of a turbulent flow heated by radiation of hot surroundings, which depends on temperature of the wall.
void TestTurbulentMixing::radiatingWall()
{
    const Channel c{80,10,40.0,1.0};
    const double prandtlNumber = 0.7;
    const double emissivity = 0.9;
    const double hotTemperature = 400.0;  // [K]

    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,1,viscosity);
    setUpHeat(model,prandtlNumber);
    RSurface &rWall = model.getSurface(2);
    for (uint i=rWall.getNBoundaryConditions();i>0;i--)
    {
        if (rWall.getBoundaryCondition(i-1).getType() == R_BOUNDARY_CONDITION_TEMPERATURE)
        {
            rWall.removeBoundaryCondition(i-1);
        }
    }
    RMaterial material(RMaterial::Solid);
    material.setName("Wall");
    RMaterialProperty emissivityProperty(RMaterialProperty::Emissivity);
    emissivityProperty.clear();
    emissivityProperty.add(293.15,emissivity);
    material.add(emissivityProperty);
    rWall.setMaterial(material);

    RBoundaryCondition bc(R_BOUNDARY_CONDITION_RADIATION);
    for (RVariableType type : { R_VARIABLE_RADIATION_EMITTER, R_VARIABLE_RADIATION_RECEIVER, R_VARIABLE_PATCH_SIZE, R_VARIABLE_PATCH_AREA })
    {
        RConditionComponent &rComponent = bc.getComponent(bc.findComponentPosition(type));
        rComponent.clear();
        rComponent.add(0.0,1.0);
    }
    rWall.addBoundaryCondition(bc);
    for (uint i=rWall.getNEnvironmentConditions();i>0;i--)
    {
        rWall.removeEnvironmentCondition(i-1);
    }
    REnvironmentCondition ec(R_ENVIRONMENT_CONDITION_TEMPERATURE);
    RConditionComponent &rComponent = ec.getComponent(ec.findComponentPosition(R_VARIABLE_TEMPERATURE));
    rComponent.clear();
    rComponent.add(0.0,hotTemperature);
    rWall.addEnvironmentCondition(ec);

    const QTemporaryDir directory;
    model.getProblemSetup().getRadiationSetup().setResolution(R_RADIATION_RESOLUTION_LOW);
    model.getProblemSetup().getRadiationSetup().setViewFactorMatrixFile(directory.filePath("channel.rbv"));

    RProblemTaskItem taskTree;
    taskTree.setNIterations(30);
    taskTree.setCvgValue(1.0e-6);
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_FLUID_HEAT));
    taskTree.addChild(RProblemTaskItem(R_PROBLEM_RADIATIVE_HEAT));
    model.setProblemTaskTree(taskTree);

    // Solver clears results on construction
    RSolver solver(model,QString(),QString());
    prescribeTurbulentFlow(model,c);
    solver.run();

    // Mean over the developed part, heat on both sides of the wall has to be the same
    const double uTau = c.speed * std::sqrt(0.5 * 0.073 * std::pow(2.0 * density * c.speed * height / viscosity,-0.25));
    double radiated = 0.0;
    double expected = 0.0;
    uint nElements = 0;
    for (uint i=0;i<rWall.size();i++)
    {
        const RElement &rElement = model.getElement(rWall.get(i));
        double x = 0.0;
        double temperature = 0.0;
        for (uint j=0;j<3;j++)
        {
            x += position(model,rElement.getNodeId(j))[0] / 3.0;
            temperature += value(model,R_VARIABLE_TEMPERATURE,rElement.getNodeId(j)) / 3.0;
        }
        if (x < 0.5*c.length || x > 0.9*c.length)
        {
            continue;
        }
        radiated += value(model,R_VARIABLE_HEAT_RADIATION,rWall.get(i));
        expected += emissivity * 5.670367e-8 * (std::pow(hotTemperature,4) - std::pow(temperature,4));
        nElements++;
    }
    double carried = 0.0;
    uint nSections = 0;
    for (uint i=c.nx/2;i<=c.nx*9/10;i++)
    {
        const double y = position(model,c.node(i,1,0))[1];
        const double difference = value(model,R_VARIABLE_TEMPERATURE,c.node(i,0,0)) - value(model,R_VARIABLE_TEMPERATURE,c.node(i,1,0));
        carried += difference * density*heatCapacity*uTau / RTurbulentMixing::findWallLaw(density*uTau*y/viscosity,prandtlNumber);
        nSections++;
    }
    radiated /= double(nElements);
    expected /= double(nElements);
    carried /= double(nSections);

    QVERIFY(radiated > 50.0);
    QVERIFY2(std::fabs(radiated - expected) < 1.0e-3*expected,qPrintable(QString("radiation %1 W/m^2, expected %2 W/m^2").arg(radiated).arg(expected)));
    QVERIFY2(std::fabs(carried - radiated) < 0.05*radiated,qPrintable(QString("heat %1 W/m^2, radiation %2 W/m^2").arg(carried).arg(radiated)));
}

QTEST_APPLESS_MAIN(TestTurbulentMixing)

#include "tst_turbulent_mixing.moc"
