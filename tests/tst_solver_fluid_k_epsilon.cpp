#include <QTest>

#include <cmath>
#include <vector>

#include "rsolverfluid.h"
#include "turbulent_flow_models.h"

using namespace TurbulentFlowModels;

namespace
{

constexpr double cMu = 0.09;

//! Dissipation rate must be positive where turbulent kinetic energy is.
bool turbulenceIsPositive(const RModel &model)
{
    for (uint i=0;i<model.getNNodes();i++)
    {
        const double k = value(model,R_VARIABLE_TURBULENT_KINETIC_ENERGY,i);
        const double e = value(model,R_VARIABLE_TURBULENT_DISSIPATION_RATE,i);
        if (!std::isfinite(k) || !std::isfinite(e) || k <= 0.0 || e <= 0.0)
        {
            return false;
        }
    }
    return true;
}

//! Largest difference of a node variable of two models, relative to the largest value.
double relativeDifference(const RModel &a, const RModel &b, RVariableType variableType)
{
    double difference = 0.0;
    double largest = 0.0;
    for (uint i=0;i<a.getNNodes();i++)
    {
        difference = std::max(difference,std::fabs(value(a,variableType,i) - value(b,variableType,i)));
        largest = std::max(largest,std::fabs(value(a,variableType,i)));
    }
    return difference / largest;
}

//! Cube of 3 m, air enters through a square opening under the ceiling and leaves
//! through an opening at the floor of the opposite wall. Air can go around a
//! block which stands on the floor.
struct Cube
{
    static constexpr uint n = 10;
    static constexpr double size = 3.0;

    static uint node(uint i, uint j, uint k) { return i + (n+1)*(j + (n+1)*k); }
    static bool isBlock(uint i, uint j, uint k) { return (i >= 4 && i < 6 && j < 4 && k >= 4 && k < 6); }
    static bool isFluid(int i, int j, int k)
    {
        return i >= 0 && j >= 0 && k >= 0 && i < int(n) && j < int(n) && k < int(n) && !isBlock(uint(i),uint(j),uint(k));
    }
};

RModel buildCube(uint nIterations)
{
    RModel model;
    const uint n = Cube::n;

    // Nodes inside of the block belong to no element.
    model.setNNodes((n+1)*(n+1)*(n+1));
    for (uint k=0;k<=n;k++)
    {
        for (uint j=0;j<=n;j++)
        {
            for (uint i=0;i<=n;i++)
            {
                model.getNode(Cube::node(i,j,k)).set(Cube::size*double(i)/double(n),Cube::size*double(j)/double(n),Cube::size*double(k)/double(n));
            }
        }
    }
    auto forEachCell = [](auto function)
    {
        for (int k=0;k<int(Cube::n);k++)
        {
            for (int j=0;j<int(Cube::n);j++)
            {
                for (int i=0;i<int(Cube::n);i++)
                {
                    if (Cube::isFluid(i,j,k))
                    {
                        function(i,j,k);
                    }
                }
            }
        }
    };
    forEachCell([&model](int ci, int cj, int ck)
    {
        const uint i = uint(ci), j = uint(cj), k = uint(ck);
        addHexahedron(model,{ Cube::node(i,j,k),Cube::node(i+1,j,k),Cube::node(i+1,j+1,k),Cube::node(i,j+1,k),
                              Cube::node(i,j,k+1),Cube::node(i+1,j,k+1),Cube::node(i+1,j+1,k+1),Cube::node(i,j+1,k+1) });
    });
    // Inflow, outflow and walls. Diagonals of faces follow the tetrahedra.
    for (uint group=0;group<3;group++)
    {
        forEachCell([&model,group](int ci, int cj, int ck)
        {
            const uint i = uint(ci), j = uint(cj), k = uint(ck);
            const bool middle = (k >= 3 && k < 7);
            const uint low = (ci == 0 && cj >= 7 && cj < 9 && middle) ? 0 : 2;
            const uint high = (i == Cube::n-1 && j >= 1 && j < 3 && middle) ? 1 : 2;
            if (!Cube::isFluid(ci-1,cj,ck) && low == group)
            {
                addQuad(model,group,Cube::node(i,j,k),Cube::node(i,j,k+1),Cube::node(i,j+1,k+1),Cube::node(i,j+1,k));
            }
            if (!Cube::isFluid(ci+1,cj,ck) && high == group)
            {
                addQuad(model,group,Cube::node(i+1,j,k),Cube::node(i+1,j+1,k),Cube::node(i+1,j+1,k+1),Cube::node(i+1,j,k+1));
            }
            if (group != 2)
            {
                return;
            }
            if (!Cube::isFluid(ci,cj-1,ck))
            {
                addQuad(model,group,Cube::node(i,j,k),Cube::node(i+1,j,k),Cube::node(i+1,j,k+1),Cube::node(i,j,k+1));
            }
            if (!Cube::isFluid(ci,cj+1,ck))
            {
                addQuad(model,group,Cube::node(i,j+1,k),Cube::node(i,j+1,k+1),Cube::node(i+1,j+1,k+1),Cube::node(i+1,j+1,k));
            }
            if (!Cube::isFluid(ci,cj,ck-1))
            {
                addQuad(model,group,Cube::node(i,j,k),Cube::node(i,j+1,k),Cube::node(i+1,j+1,k),Cube::node(i+1,j,k));
            }
            if (!Cube::isFluid(ci,cj,ck+1))
            {
                addQuad(model,group,Cube::node(i,j,k+1),Cube::node(i+1,j,k+1),Cube::node(i+1,j+1,k+1),Cube::node(i,j+1,k+1));
            }
        });
    }
    setUp(model,R_TURBULENCE_MODEL_K_EPSILON,nIterations,1.0,viscosity);

    return model;
}

}

class TestSolverFluidKEpsilon : public QObject
{
    Q_OBJECT

private slots:

    void turbulenceDecays();
    void inflowValues();
    void slowFlowStaysLaminar();
    void turbulentChannel_data();
    void turbulentChannel();
    void transientReachesSteadyState();
    void restartContinues_data();
    void restartContinues();
    void changedModelRemovesResults();
    void roomMatchesMeasurements();
    void cubeWithBlock();
};

//! Behind a grid turbulence only decays: k = k0*(1 + 0.92*e0*t/k0)^(-1/0.92).
//! The layer at the wall of a short channel does not reach the symmetry plane.
void TestSolverFluidKEpsilon::turbulenceDecays()
{
    const Channel c{24,10,6.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_K_EPSILON,60);
    model.getProblemSetup().getFluidSetup().setTurbulenceIntensity(0.1);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));

    const uint first = 4;
    const double k0 = value(model,R_VARIABLE_TURBULENT_KINETIC_ENERGY,c.node(first,c.ny,0));
    const double e0 = value(model,R_VARIABLE_TURBULENT_DISSIPATION_RATE,c.node(first,c.ny,0));
    double time = 0.0;
    for (uint i=first+1;i<=c.nx;i++)
    {
        const double u1 = value(model,R_VARIABLE_VELOCITY,c.node(i-1,c.ny,0));
        const double u2 = value(model,R_VARIABLE_VELOCITY,c.node(i,c.ny,0));
        time += c.length/double(c.nx) * 2.0/(u1 + u2);

        const double decay = 1.0 + 0.92*e0*time/k0;
        const double expectedK = k0*std::pow(decay,-1.0/0.92);
        const double expectedE = e0*std::pow(decay,-1.92/0.92);
        const double k = value(model,R_VARIABLE_TURBULENT_KINETIC_ENERGY,c.node(i,c.ny,0));
        const double e = value(model,R_VARIABLE_TURBULENT_DISSIPATION_RATE,c.node(i,c.ny,0));
        QVERIFY2(std::fabs(k - expectedK) < 0.06*expectedK,qPrintable(QString("k %1, expected %2").arg(k).arg(expectedK)));
        QVERIFY2(std::fabs(e - expectedE) < 0.06*expectedE,qPrintable(QString("epsilon %1, expected %2").arg(e).arg(expectedE)));
    }
    // It has to decay by enough for the check to mean something.
    QVERIFY(value(model,R_VARIABLE_TURBULENT_KINETIC_ENERGY,c.node(c.nx,c.ny,0)) < 0.7*k0);
}

void TestSolverFluidKEpsilon::inflowValues()
{
    const Channel c{10,5,5.0,2.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_K_EPSILON,30);
    model.getProblemSetup().getFluidSetup().setTurbulenceIntensity(0.08);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));

    // k = 3/2*(I*u)^2, eddies of 0.07 of the distance between the plates. Values
    // follow it by relaxed steps, so they are close and not equal.
    const double k = 1.5*std::pow(0.08*c.speed,2);
    const double e = std::pow(cMu,0.75)*std::pow(k,1.5)/(0.07*2.0*height);
    for (uint j=1;j<=c.ny;j++)
    {
        const double computedK = value(model,R_VARIABLE_TURBULENT_KINETIC_ENERGY,c.node(0,j,0));
        const double computedE = value(model,R_VARIABLE_TURBULENT_DISSIPATION_RATE,c.node(0,j,0));
        QVERIFY2(std::fabs(computedK - k) < 1.0e-4*k,qPrintable(QString("k %1, expected %2").arg(computedK).arg(k)));
        QVERIFY2(std::fabs(computedE - e) < 1.0e-4*e,qPrintable(QString("epsilon %1, expected %2").arg(computedE).arg(e)));
    }
}

void TestSolverFluidKEpsilon::slowFlowStaysLaminar()
{
    const Channel c{10,6,4.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_K_EPSILON,100,1.2);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));
    QVERIFY(turbulenceIsPositive(model));

    const double expected = 3.0*1.2*c.speed/(height*height);
    const double computed = pressureGradient(model,c);
    QVERIFY2(std::fabs(computed - expected) < 0.1*expected,qPrintable(QString("dp/dx %1, expected %2").arg(computed).arg(expected)));
}

void TestSolverFluidKEpsilon::turbulentChannel_data()
{
    QTest::addColumn<uint>("ny");
    QTest::addColumn<double>("speed");
    QTest::addColumn<double>("maxDrop");

    // Pressure drop relative to the correlation of Dean
    QTest::newRow("coarse") << 5u << 1.0 << 1.45;
    QTest::newRow("fine") << 10u << 1.0 << 1.30;
    QTest::newRow("fast") << 10u << 5.0 << 1.45;
}

void TestSolverFluidKEpsilon::turbulentChannel()
{
    QFETCH(uint,ny);
    QFETCH(double,speed);
    QFETCH(double,maxDrop);

    const Channel c{30,ny,60.0,speed};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_K_EPSILON,80);

    QString errorMessage;
    QStringList warnings;
    QVERIFY2(runSolver(model,errorMessage,warnings),qPrintable(errorMessage));
    QVERIFY2(warnings.isEmpty(),qPrintable(warnings.join(' ')));
    QVERIFY(turbulenceIsPositive(model));

    const double gradient = pressureGradient(model,c);
    const double dean = 0.5*density*speed*speed*0.073*std::pow(2.0*height*density*speed/viscosity,-0.25);
    QVERIFY2(gradient > 0.95*dean && gradient < maxDrop*dean,qPrintable(QString("dp/dx %1, Dean %2").arg(gradient).arg(dean)));

    // In the logarithmic layer k = uTau^2/sqrt(cMu).
    const uint i = 3*c.nx/4;
    const double y = height/double(ny);
    double uPlus = 0.0;
    double yPlus = 0.0;
    const double u = value(model,R_VARIABLE_VELOCITY,c.node(i,1,0));
    RSolverFluid::findWallLaw(density*u*y/viscosity,uPlus,yPlus);
    const double expected = (u/uPlus)*(u/uPlus)/std::sqrt(cMu);
    const double k = value(model,R_VARIABLE_TURBULENT_KINETIC_ENERGY,c.node(i,1,0));
    QVERIFY2(std::fabs(k - expected) < 0.2*expected,qPrintable(QString("k %1, expected %2").arg(k).arg(expected)));

    // Viscosity stored on elements follows k and epsilon stored on nodes.
    for (uint e=0;e<model.getNElements();e++)
    {
        const RElement &element = model.getElement(e);
        if (element.getType() != R_ELEMENT_TETRA1)
        {
            continue;
        }
        double meanK = 0.0;
        double meanE = 0.0;
        bool atWall = false;
        for (uint n=0;n<element.size();n++)
        {
            const uint nodeID = element.getNodeId(n);
            atWall = atWall || position(model,nodeID)[1] <= 0.0;
            meanK += value(model,R_VARIABLE_TURBULENT_KINETIC_ENERGY,nodeID)/double(element.size());
            meanE += value(model,R_VARIABLE_TURBULENT_DISSIPATION_RATE,nodeID)/double(element.size());
        }
        if (atWall)
        {
            continue;
        }
        const double expectedViscosity = density*cMu*meanK*meanK/meanE;
        const double computed = value(model,R_VARIABLE_TURBULENT_VISCOSITY,e);
        QVERIFY2(std::fabs(computed - expectedViscosity) < 1.0e-2*expectedViscosity,
                 qPrintable(QString("element %1: turbulent viscosity %2, expected %3").arg(e).arg(computed).arg(expectedViscosity)));
    }
}

void TestSolverFluidKEpsilon::transientReachesSteadyState()
{
    const Channel c{20,5,5.0,1.0};

    RModel steady = buildChannel(c,R_TURBULENCE_MODEL_K_EPSILON,80);
    RModel transient = buildChannel(c,R_TURBULENCE_MODEL_K_EPSILON,10);
    setUpTimeSolver(transient,25,1.0);

    QString errorMessage;
    QVERIFY2(runSolver(steady,errorMessage),qPrintable(errorMessage));
    QVERIFY2(runSolver(transient,errorMessage),qPrintable(errorMessage));

    for (RVariableType variableType : {R_VARIABLE_VELOCITY,R_VARIABLE_TURBULENT_KINETIC_ENERGY,R_VARIABLE_TURBULENT_DISSIPATION_RATE})
    {
        const double difference = relativeDifference(steady,transient,variableType);
        QVERIFY2(difference < 0.01,qPrintable(QString("%1: %2").arg(RVariable::getName(variableType)).arg(difference)));
    }
}

void TestSolverFluidKEpsilon::restartContinues_data()
{
    QTest::addColumn<int>("turbulenceModel");

    QTest::newRow("zero-equation") << int(R_TURBULENCE_MODEL_ZERO_EQUATION);
    QTest::newRow("k-epsilon") << int(R_TURBULENCE_MODEL_K_EPSILON);
}

//! A converged solution stays where it is when it is restarted.
void TestSolverFluidKEpsilon::restartContinues()
{
    QFETCH(int,turbulenceModel);
    const RTurbulenceModel model = RTurbulenceModel(turbulenceModel);

    const Channel c{20,5,5.0,1.0};
    const uint nIterations = 80;

    RModel converged = buildChannel(c,model,nIterations);
    QString errorMessage;
    QVERIFY2(runSolver(converged,errorMessage),qPrintable(errorMessage));

    // Few passes are enough to stay at the solution, and far too few to find it
    // from a fluid at rest.
    RModel fresh = buildChannel(c,model,4);
    QVERIFY2(runSolver(fresh,errorMessage),qPrintable(errorMessage));
    QVERIFY(relativeDifference(converged,fresh,R_VARIABLE_VELOCITY) > 0.01);

    RModel restarted = converged;
    restarted.getProblemSetup().setRestart(true);
    RProblemTaskItem taskTree = restarted.getProblemTaskTree();
    taskTree.setNIterations(4);
    restarted.setProblemTaskTree(taskTree);
    QVERIFY2(runSolver(restarted,errorMessage),qPrintable(errorMessage));

    std::vector<RVariableType> variableTypes = {R_VARIABLE_VELOCITY,R_VARIABLE_PRESSURE};
    if (model == R_TURBULENCE_MODEL_K_EPSILON)
    {
        variableTypes.push_back(R_VARIABLE_TURBULENT_KINETIC_ENERGY);
        variableTypes.push_back(R_VARIABLE_TURBULENT_DISSIPATION_RATE);
    }
    for (RVariableType variableType : variableTypes)
    {
        const double difference = relativeDifference(converged,restarted,variableType);
        QVERIFY2(difference < 1.0e-3,qPrintable(QString("%1: %2").arg(RVariable::getName(variableType)).arg(difference)));
    }
}

void TestSolverFluidKEpsilon::changedModelRemovesResults()
{
    const Channel c{10,5,5.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_K_EPSILON,2);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));
    QVERIFY(model.findVariable(R_VARIABLE_TURBULENT_KINETIC_ENERGY) != RConstants::eod);
    QVERIFY(model.findVariable(R_VARIABLE_TURBULENT_DISSIPATION_RATE) != RConstants::eod);

    model.getProblemSetup().getFluidSetup().setTurbulenceModel(R_TURBULENCE_MODEL_ZERO_EQUATION);
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));
    QVERIFY(model.findVariable(R_VARIABLE_TURBULENT_KINETIC_ENERGY) == RConstants::eod);
    QVERIFY(model.findVariable(R_VARIABLE_TURBULENT_DISSIPATION_RATE) == RConstants::eod);
    QVERIFY(model.findVariable(R_VARIABLE_TURBULENT_VISCOSITY) != RConstants::eod);
}

//! Measurements of IEA Annex 20 in the middle between the side walls.
void TestSolverFluidKEpsilon::roomMatchesMeasurements()
{
    const Room r;
    RModel model = buildRoom(r,R_TURBULENCE_MODEL_K_EPSILON,3);
    setUpTimeSolver(model,15,20.0);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));
    QVERIFY(turbulenceIsPositive(model));

    // Velocity profile two heights away from the inflow
    uint column = 0;
    while (r.x[column] < 2.0*Room::height - 1.0e-6)
    {
        column++;
    }
    double jet = 0.0;
    double returnFlow = 0.0;
    for (uint j=0;j<=r.ny();j++)
    {
        const double u = value(model,R_VARIABLE_VELOCITY,r.node(column,j,0)) / Room::speed;
        jet = std::max(jet,u);
        returnFlow = std::min(returnFlow,u);
    }
    // Measured 0.64 and -0.32. On this coarse mesh the model gives 0.69 and -0.50,
    // zero-equation model 0.73 and -0.58. Three times finer mesh gives 0.68 and
    // -0.40.
    QVERIFY2(std::fabs(jet - 0.64) < 0.08,qPrintable(QString::number(jet)));
    QVERIFY2(std::fabs(returnFlow + 0.32) < 0.21,qPrintable(QString::number(returnFlow)));
}

void TestSolverFluidKEpsilon::cubeWithBlock()
{
    RModel model = buildCube(3);
    setUpTimeSolver(model,15,5.0);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));

    double maxSpeed = 0.0;
    double maxViscosity = 0.0;
    for (uint e=0;e<model.getNElements();e++)
    {
        const RElement &element = model.getElement(e);
        maxViscosity = std::max(maxViscosity,value(model,R_VARIABLE_TURBULENT_VISCOSITY,e));
        for (uint n=0;n<element.size();n++)
        {
            const uint nodeID = element.getNodeId(n);
            const RR3Vector v(value(model,R_VARIABLE_VELOCITY,nodeID,0),
                              value(model,R_VARIABLE_VELOCITY,nodeID,1),
                              value(model,R_VARIABLE_VELOCITY,nodeID,2));
            QVERIFY(std::isfinite(v.length()));
            maxSpeed = std::max(maxSpeed,v.length());
            QVERIFY(value(model,R_VARIABLE_TURBULENT_KINETIC_ENERGY,nodeID) > 0.0);
            QVERIFY(value(model,R_VARIABLE_TURBULENT_DISSIPATION_RATE,nodeID) > 0.0);
        }
    }
    // Nothing is much faster than the supplied air, and the flow is turbulent.
    QVERIFY2(maxSpeed < 1.5,qPrintable(QString::number(maxSpeed)));
    QVERIFY2(maxViscosity > 10.0*viscosity,qPrintable(QString::number(maxViscosity)));

    // Nodes inside of the block have no turbulence.
    QCOMPARE(value(model,R_VARIABLE_TURBULENT_KINETIC_ENERGY,Cube::node(5,1,5)),0.0);

    // The same flow rate enters and passes a section behind the block. The outlet
    // itself is too coarse to check: laminar flow loses as much there.
    const uint section = 8;
    const double cellArea = std::pow(Cube::size/double(Cube::n),2);
    double inflow = 0.0;
    double sectionFlow = 0.0;
    for (uint k=0;k<Cube::n;k++)
    {
        for (uint j=0;j<Cube::n;j++)
        {
            for (uint c=0;c<4;c++)
            {
                inflow += 0.25*cellArea*value(model,R_VARIABLE_VELOCITY,Cube::node(0,j+c%2,k+c/2));
                sectionFlow += 0.25*cellArea*value(model,R_VARIABLE_VELOCITY,Cube::node(section,j+c%2,k+c/2));
            }
        }
    }
    QVERIFY(inflow > 0.0);
    QVERIFY2(std::fabs(inflow - sectionFlow) < 0.05*inflow,qPrintable(QString("inflow %1, section %2").arg(inflow).arg(sectionFlow)));
}

QTEST_GUILESS_MAIN(TestSolverFluidKEpsilon)

#include "tst_solver_fluid_k_epsilon.moc"
