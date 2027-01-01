#include <QTest>

#include <cmath>
#include <limits>
#include <vector>

#include "rsolverfluid.h"
#include "rwalldistance.h"
#include "turbulent_flow_models.h"

using namespace TurbulentFlowModels;

class TestSolverFluidTurbulence : public QObject
{
    Q_OBJECT

private slots:

    void wallLaw_data();
    void wallLaw();
    void distanceToTriangle();
    void distanceTreeMatchesAllTriangles();
    void laminarChannelHasNoTurbulenceResults();
    void lowReynoldsNumberStaysLaminar();
    void turbulentChannel_data();
    void turbulentChannel();
    void transientReachesSteadyState();
    void flowRates_data();
    void flowRates();
    void lostFlowIsReported();
    void lostFlowIsReportedOnce();
    void transientRoom_data();
    void transientRoom();
    void transientRoomPassesConverge();
    void laminarRunRemovesTurbulenceResults();
    void modelWithoutWallsIsLaminar();
    void highReynoldsNumberIsReported_data();
    void highReynoldsNumberIsReported();
    void highReynoldsNumberIsReportedOnce();
};

void TestSolverFluidTurbulence::wallLaw_data()
{
    QTest::addColumn<double>("yPlus");
    QTest::addColumn<double>("expected");
    QTest::addColumn<double>("tolerance");

    // Viscous sublayer u+ = y+, logarithmic layer u+ = ln(y+)/0.41 + 5.
    QTest::newRow("sublayer 0.1") << 0.1 << 0.1 << 1.0e-3;
    QTest::newRow("sublayer 1") << 1.0 << 1.0 << 0.01;
    QTest::newRow("log 200") << 200.0 << std::log(200.0)/0.41 + 5.0 << 0.02;
    QTest::newRow("log 1e4") << 1.0e4 << std::log(1.0e4)/0.41 + 5.0 << 0.01;
    QTest::newRow("log 1e7") << 1.0e7 << std::log(1.0e7)/0.41 + 5.0 << 0.01;
}

void TestSolverFluidTurbulence::wallLaw()
{
    QFETCH(double,yPlus);
    QFETCH(double,expected);
    QFETCH(double,tolerance);

    double u = 0.0;
    double y = 0.0;
    RSolverFluid::findWallLaw(expected*yPlus,u,y);

    QVERIFY2(std::fabs(u - expected) < tolerance*expected,qPrintable(QString("u+ %1, expected %2").arg(u).arg(expected)));
    QVERIFY(std::fabs(u*y - expected*yPlus) < 1.0e-9*expected*yPlus);

    RSolverFluid::findWallLaw(0.0,u,y);
    QCOMPARE(u,0.0);
    QCOMPARE(y,0.0);
}

void TestSolverFluidTurbulence::distanceToTriangle()
{
    const RR3Vector a(0.0,0.0,0.0), b(1.0,0.0,0.0), c(0.0,1.0,0.0);

    // Face, edge, vertex
    QCOMPARE(RWallDistance::findSquaredDistance(RR3Vector(0.2,0.2,3.0),a,b,c),9.0);
    QCOMPARE(RWallDistance::findSquaredDistance(RR3Vector(0.5,-2.0,0.0),a,b,c),4.0);
    QCOMPARE(RWallDistance::findSquaredDistance(RR3Vector(4.0,0.0,4.0),a,b,c),25.0);
    // Line and point
    QCOMPARE(RWallDistance::findSquaredDistance(RR3Vector(0.5,2.0,0.0),a,b,b),4.0);
    QCOMPARE(RWallDistance::findSquaredDistance(RR3Vector(0.0,0.0,2.0),a,a,a),4.0);

    RWallDistance empty;
    empty.build();
    QVERIFY(std::isinf(empty.findDistance(a)));
}

void TestSolverFluidTurbulence::distanceTreeMatchesAllTriangles()
{
    // Repeatable pseudo-random numbers from 0 to 1.
    uint state = 1;
    auto random = [&state]() { state = state*1664525u + 1013904223u; return double(state >> 8) / double(1u << 24); };
    auto randomVector = [&random](double size) { double x = size*random(); double y = size*random(); return RR3Vector(x,y,size*random()); };

    RWallDistance wallDistance;
    std::vector<RR3Vector> v;
    for (uint i=0;i<500;i++)
    {
        const RR3Vector origin(randomVector(10.0));
        for (uint j=0;j<3;j++)
        {
            const RR3Vector offset(randomVector(1.0));
            v.push_back(RR3Vector(origin[0]+offset[0],origin[1]+offset[1],origin[2]+offset[2]));
        }
        wallDistance.addTriangle(v[3*i],v[3*i+1],v[3*i+2]);
    }
    wallDistance.build();

    for (uint i=0;i<500;i++)
    {
        const RR3Vector p(randomVector(12.0));
        double nearest = std::numeric_limits<double>::infinity();
        for (uint j=0;j<500;j++)
        {
            nearest = std::min(nearest,RWallDistance::findSquaredDistance(p,v[3*j],v[3*j+1],v[3*j+2]));
        }
        QCOMPARE(wallDistance.findDistance(p),std::sqrt(nearest));
    }
}

void TestSolverFluidTurbulence::laminarChannelHasNoTurbulenceResults()
{
    const Channel c{10,6,4.0,1.0};
    const double mu = 1.2;
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,100,mu);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));

    QVERIFY(model.findVariable(R_VARIABLE_TURBULENT_VISCOSITY) == RConstants::eod);
    QVERIFY(model.findVariable(R_VARIABLE_Y_PLUS) == RConstants::eod);

    // Plane Poiseuille flow
    const double expected = 3.0*mu*c.speed/(height*height);
    const double computed = pressureGradient(model,c);
    QVERIFY2(std::fabs(computed - expected) < 0.1*expected,qPrintable(QString("dp/dx %1, expected %2").arg(computed).arg(expected)));
}

//! Wall treatment adds nothing in the viscous sublayer.
void TestSolverFluidTurbulence::lowReynoldsNumberStaysLaminar()
{
    const Channel c{10,6,4.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_ZERO_EQUATION,100,1.2);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));

    QVERIFY(value(model,R_VARIABLE_Y_PLUS,c.node(5,0,0)) < 1.0);

    const double expected = 3.0*1.2*c.speed/(height*height);
    const double computed = pressureGradient(model,c);
    QVERIFY2(std::fabs(computed - expected) < 0.1*expected,qPrintable(QString("dp/dx %1, expected %2").arg(computed).arg(expected)));
}

void TestSolverFluidTurbulence::turbulentChannel_data()
{
    QTest::addColumn<uint>("ny");
    QTest::addColumn<double>("speed");

    QTest::newRow("coarse") << 5u << 1.0;
    QTest::newRow("fine") << 10u << 1.0;
    QTest::newRow("slow") << 10u << 0.5;
    QTest::newRow("fast") << 10u << 5.0;
}

void TestSolverFluidTurbulence::turbulentChannel()
{
    QFETCH(uint,ny);
    QFETCH(double,speed);

    // Long enough for the profile to develop, only then the pressure drop is
    // balanced by the wall alone.
    const Channel c{30,ny,30.0,speed};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_ZERO_EQUATION,60);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));

    // Mass is conserved: mean speed over the cross section, integrated as the
    // linear elements see it. The inflow is zero at the wall node, so half of the
    // flow of the first layer does not enter the channel.
    const double meanInflow = speed*(1.0 - 0.5/double(ny));
    const uint i = 3*c.nx/4;
    double mean = 0.0;
    for (uint j=0;j<ny;j++)
    {
        mean += 0.5*(value(model,R_VARIABLE_VELOCITY,c.node(i,j,0)) + value(model,R_VARIABLE_VELOCITY,c.node(i,j+1,0)))/double(ny);
    }
    QVERIFY2(std::fabs(mean - meanInflow) < 0.01*speed,qPrintable(QString("mean speed %1, inflow %2").arg(mean).arg(meanInflow)));

    // The first node lies on the law of the wall.
    const double y = height/double(ny);
    const double u = value(model,R_VARIABLE_VELOCITY,c.node(i,1,0));
    double uPlus = 0.0;
    double yPlus = 0.0;
    RSolverFluid::findWallLaw(density*u*y/viscosity,uPlus,yPlus);
    const double computedYPlus = value(model,R_VARIABLE_Y_PLUS,c.node(i,0,0));
    QVERIFY2(std::fabs(computedYPlus - yPlus) < 0.02*yPlus,qPrintable(QString("y+ %1, expected %2").arg(computedYPlus).arg(yPlus)));
    QCOMPARE(value(model,R_VARIABLE_Y_PLUS,c.node(i,2,0)),0.0);

    // Pressure drop balances the wall shear stress.
    const double shearStress = density*(u/uPlus)*(u/uPlus);
    const double gradient = pressureGradient(model,c);
    QVERIFY2(std::fabs(gradient*height - shearStress) < 0.15*shearStress,
             qPrintable(QString("dp/dx %1, wall shear stress %2").arg(gradient).arg(shearStress)));

    // Correlation of Dean for channels. The model is known to overestimate it.
    const double dean = 0.5*density*speed*speed*0.073*std::pow(2.0*height*density*speed/viscosity,-0.25);
    QVERIFY2(gradient > dean && gradient < 1.8*dean,qPrintable(QString("dp/dx %1, Dean %2").arg(gradient).arg(dean)));

    // Away from the wall the viscosity follows the zero-equation model.
    uint nChecked = 0;
    for (uint e=0;e<model.getNElements();e++)
    {
        const RElement &element = model.getElement(e);
        if (element.getType() != R_ELEMENT_TETRA1)
        {
            continue;
        }
        double distance = 0.0;
        double nearest = height;
        RR3Vector v(0.0,0.0,0.0);
        for (uint n=0;n<element.size();n++)
        {
            const uint nodeID = element.getNodeId(n);
            const double yn = position(model,nodeID)[1];
            distance += yn/double(element.size());
            nearest = std::min(nearest,yn);
            for (uint k=0;k<3;k++)
            {
                v[k] += value(model,R_VARIABLE_VELOCITY,nodeID,k)/double(element.size());
            }
        }
        if (nearest <= 0.0)
        {
            continue;
        }
        const double expected = 0.03874*density*v.length()*distance;
        const double computed = value(model,R_VARIABLE_TURBULENT_VISCOSITY,e);
        QVERIFY2(std::fabs(computed - expected) < 1.0e-3*expected,
                 qPrintable(QString("element %1: turbulent viscosity %2, expected %3").arg(e).arg(computed).arg(expected)));
        nChecked++;
    }
    QVERIFY(nChecked > 0);
}

void TestSolverFluidTurbulence::transientReachesSteadyState()
{
    const Channel c{20,5,5.0,1.0};

    RModel steady = buildChannel(c,R_TURBULENCE_MODEL_ZERO_EQUATION,60);
    RModel transient = buildChannel(c,R_TURBULENCE_MODEL_ZERO_EQUATION,10);
    setUpTimeSolver(transient,20,1.0);

    QString errorMessage;
    QVERIFY2(runSolver(steady,errorMessage),qPrintable(errorMessage));
    QVERIFY2(runSolver(transient,errorMessage),qPrintable(errorMessage));

    for (uint i=0;i<steady.getNNodes();i++)
    {
        const double expected = value(steady,R_VARIABLE_VELOCITY,i);
        const double computed = value(transient,R_VARIABLE_VELOCITY,i);
        QVERIFY2(std::fabs(computed - expected) < 0.01*c.speed,qPrintable(QString("node %1: %2, steady %3").arg(i).arg(computed).arg(expected)));
    }
}

void TestSolverFluidTurbulence::flowRates_data()
{
    QTest::addColumn<bool>("hexahedra");
    QTest::addColumn<double>("growth");

    QTest::newRow("tetrahedra") << false << 0.0;
    QTest::newRow("hexahedra") << true << 0.0;
    QTest::newRow("tetrahedra, more outflow") << false << 0.1;
    QTest::newRow("hexahedra, more outflow") << true << 0.1;
}

//! Speed grows along the channel, so outflow is known.
void TestSolverFluidTurbulence::flowRates()
{
    QFETCH(bool,hexahedra);
    QFETCH(double,growth);

    const Channel c{4,3,2.0,1.5};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,1);
    if (hexahedra)
    {
        RModel hexahedronModel;
        hexahedronModel.setNNodes(model.getNNodes());
        for (uint i=0;i<model.getNNodes();i++)
        {
            hexahedronModel.getNode(i) = model.getNode(i);
        }
        for (uint j=0;j<c.ny;j++)
        {
            for (uint i=0;i<c.nx;i++)
            {
                const uint h[8] = { c.node(i,j,0),c.node(i+1,j,0),c.node(i+1,j+1,0),c.node(i,j+1,0),
                                    c.node(i,j,1),c.node(i+1,j,1),c.node(i+1,j+1,1),c.node(i,j+1,1) };
                RElement element(R_ELEMENT_HEXA1);
                for (uint n=0;n<8;n++)
                {
                    element.setNodeId(n,h[n]);
                }
                hexahedronModel.addElement(element,true,0);
            }
        }
        model = hexahedronModel;
    }

    RVariable &velocity = model.getVariable(model.addVariable(R_VARIABLE_VELOCITY));
    velocity.setApplyType(R_VARIABLE_APPLY_NODE);
    velocity.resize(3,model.getNNodes());
    for (uint i=0;i<model.getNNodes();i++)
    {
        velocity.setValue(0,i,c.speed*(1.0 + growth*position(model,i)[0]/c.length));
        velocity.setValue(1,i,0.0);
        velocity.setValue(2,i,0.0);
    }

    double inflow = 0.0;
    double outflow = 0.0;
    RSolverFluid::findFlowRates(model,RBVector(model.getNElements(),true),inflow,outflow);

    QVERIFY2(std::fabs(inflow - c.speed*height*width) < 1.0e-12,qPrintable(QString::number(inflow)));
    QVERIFY2(std::fabs(outflow - (1.0 + growth)*c.speed*height*width) < 1.0e-12,qPrintable(QString::number(outflow)));
}

void TestSolverFluidTurbulence::lostFlowIsReported()
{
    const Channel c{30,5,30.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_ZERO_EQUATION,60);

    QString errorMessage;
    QStringList warnings;
    QVERIFY2(runSolver(model,errorMessage,warnings),qPrintable(errorMessage));
    QVERIFY2(warnings.isEmpty(),qPrintable(warnings.join(' ')));

    // Too few iterations of the matrix solver lose the mass balance.
    model = buildChannel(c,R_TURBULENCE_MODEL_ZERO_EQUATION,60);
    model.getMatrixSolverConf(RMatrixSolverConf::GMRES).setNInnerIterations(100);
    QVERIFY2(runSolver(model,errorMessage,warnings),qPrintable(errorMessage));
    QCOMPARE(warnings.size(),1);
}

void TestSolverFluidTurbulence::lostFlowIsReportedOnce()
{
    const Channel c{30,5,30.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_ZERO_EQUATION,3);
    model.getMatrixSolverConf(RMatrixSolverConf::GMRES).setNInnerIterations(10);
    setUpTimeSolver(model,5,1.0);

    QString errorMessage;
    QStringList warnings;
    QVERIFY2(runSolver(model,errorMessage,warnings),qPrintable(errorMessage));
    QCOMPARE(warnings.size(),1);
}

void TestSolverFluidTurbulence::transientRoom_data()
{
    QTest::addColumn<uint>("nTimeSteps");
    QTest::addColumn<double>("timeStepSize");
    QTest::addColumn<bool>("developed");

    QTest::newRow("short steps") << 20u << 0.5 << false;
    QTest::newRow("medium steps") << 8u << 2.0 << false;
    QTest::newRow("developed flow") << 15u << 20.0 << true;
}

//! Most of the air in a room is nearly still, so it crosses an element in many
//! time steps. Speed used to grow without limits there.
void TestSolverFluidTurbulence::transientRoom()
{
    QFETCH(uint,nTimeSteps);
    QFETCH(double,timeStepSize);
    QFETCH(bool,developed);

    const Room r;
    RModel model = buildRoom(r,R_TURBULENCE_MODEL_ZERO_EQUATION,3);
    setUpTimeSolver(model,nTimeSteps,timeStepSize);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));

    // Nothing is faster than the supplied air.
    double maxSpeed = 0.0;
    for (uint i=0;i<model.getNNodes();i++)
    {
        const double u = value(model,R_VARIABLE_VELOCITY,i,0);
        const double v = value(model,R_VARIABLE_VELOCITY,i,1);
        const double speed = std::sqrt(u*u + v*v);
        QVERIFY(std::isfinite(speed));
        maxSpeed = std::max(maxSpeed,speed);
    }
    const double inflowSpeed = value(model,R_VARIABLE_VELOCITY,r.node(0,r.ny()-1,0));
    QVERIFY2(maxSpeed < 1.1*inflowSpeed,qPrintable(QString("speed %1, inflow %2").arg(maxSpeed).arg(inflowSpeed)));

    // Peak of the jet measured one and two heights from the inflow.
    // The last section is the outlet. Flow turns there and the mesh is coarse, so
    // the flow rate is less accurate.
    const uint sections[3] = { r.nx()/3, 2*r.nx()/3, r.nx() };
    const double measured[3] = { 0.78, 0.64, 0.0 };
    for (uint s=0;s<(developed ? 3 : 2);s++)
    {
        double flowRate = 0.0;
        double peak = 0.0;
        for (uint j=0;j<r.ny();j++)
        {
            for (uint k=0;k<2;k++)
            {
                const double u1 = value(model,R_VARIABLE_VELOCITY,r.node(sections[s],j,k));
                const double u2 = value(model,R_VARIABLE_VELOCITY,r.node(sections[s],j+1,k));
                flowRate += 0.25*(u1 + u2)*(r.y[j+1] - r.y[j]);
                peak = std::max(peak,u1/Room::speed);
            }
        }
        const double inflowRate = Room::speed*Room::slot;
        QVERIFY2(std::fabs(flowRate - inflowRate) < (s < 2 ? 0.05 : 0.1)*inflowRate,
                 qPrintable(QString("section %1: flow rate %2, inflow %3").arg(s).arg(flowRate).arg(inflowRate)));
        if (developed && s < 2)
        {
            QVERIFY2(std::fabs(peak - measured[s]) < 0.2*measured[s],
                     qPrintable(QString("section %1: jet %2, measured %3").arg(s).arg(peak).arg(measured[s])));
        }
    }
}

//! Few passes are enough for a time step, more of them do not change the flow.
void TestSolverFluidTurbulence::transientRoomPassesConverge()
{
    const Room r;
    RModel few = buildRoom(r,R_TURBULENCE_MODEL_ZERO_EQUATION,3);
    RModel many = buildRoom(r,R_TURBULENCE_MODEL_ZERO_EQUATION,6);
    setUpTimeSolver(few,10,0.5);
    setUpTimeSolver(many,10,0.5);

    QString errorMessage;
    QVERIFY2(runSolver(few,errorMessage),qPrintable(errorMessage));
    QVERIFY2(runSolver(many,errorMessage),qPrintable(errorMessage));

    double difference = 0.0;
    for (uint i=0;i<few.getNNodes();i++)
    {
        difference = std::max(difference,std::fabs(value(few,R_VARIABLE_VELOCITY,i) - value(many,R_VARIABLE_VELOCITY,i)));
    }
    QVERIFY2(difference < 0.02*Room::speed,qPrintable(QString("largest difference %1 of the inflow speed").arg(difference/Room::speed)));
}

void TestSolverFluidTurbulence::laminarRunRemovesTurbulenceResults()
{
    const Channel c{10,6,4.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_ZERO_EQUATION,5,1.2);

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));
    QVERIFY(model.findVariable(R_VARIABLE_TURBULENT_VISCOSITY) != RConstants::eod);
    QVERIFY(model.findVariable(R_VARIABLE_Y_PLUS) != RConstants::eod);

    model.getProblemSetup().getFluidSetup().setTurbulenceModel(R_TURBULENCE_MODEL_NONE);
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));
    QVERIFY(model.findVariable(R_VARIABLE_TURBULENT_VISCOSITY) == RConstants::eod);
    QVERIFY(model.findVariable(R_VARIABLE_Y_PLUS) == RConstants::eod);
}

void TestSolverFluidTurbulence::modelWithoutWallsIsLaminar()
{
    const Channel c{10,6,4.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_ZERO_EQUATION,5,1.2);
    model.getSurface(2).removeBoundaryCondition(R_BOUNDARY_CONDITION_WALL);
    model.getSurface(2).addBoundaryCondition(RBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS));

    QString errorMessage;
    QVERIFY2(runSolver(model,errorMessage),qPrintable(errorMessage));
    QVERIFY(model.findVariable(R_VARIABLE_TURBULENT_VISCOSITY) == RConstants::eod);
}

void TestSolverFluidTurbulence::highReynoldsNumberIsReported_data()
{
    QTest::addColumn<int>("turbulenceModel");
    QTest::addColumn<double>("reynoldsNumber");
    QTest::addColumn<bool>("reported");

    QTest::newRow("laminar") << int(R_TURBULENCE_MODEL_NONE) << 1500.0 << false;
    QTest::newRow("turbulent") << int(R_TURBULENCE_MODEL_NONE) << 3500.0 << true;
    QTest::newRow("turbulence model") << int(R_TURBULENCE_MODEL_ZERO_EQUATION) << 3500.0 << false;
}

//! Developed flow has 1.5 times the mean velocity in the middle, one half of the channel height from
//! the wall.
void TestSolverFluidTurbulence::highReynoldsNumberIsReported()
{
    QFETCH(int,turbulenceModel);
    QFETCH(double,reynoldsNumber);
    QFETCH(bool,reported);

    const Channel c{10,6,4.0,1.0};
    RModel model = buildChannel(c,RTurbulenceModel(turbulenceModel),30,density*c.speed*height/reynoldsNumber);

    QString errorMessage;
    QStringList warnings;
    QVERIFY2(runSolver(model,errorMessage,warnings),qPrintable(errorMessage));
    QCOMPARE(warnings.filter("Reynolds number").size(),reported ? 1 : 0);
}

void TestSolverFluidTurbulence::highReynoldsNumberIsReportedOnce()
{
    const Channel c{10,6,4.0,1.0};
    RModel model = buildChannel(c,R_TURBULENCE_MODEL_NONE,3);
    setUpTimeSolver(model,4,0.1);

    QString errorMessage;
    QStringList warnings;
    QVERIFY2(runSolver(model,errorMessage,warnings),qPrintable(errorMessage));
    QCOMPARE(warnings.filter("Reynolds number").size(),1);

    // Without walls there is no length to find it from.
    model = buildChannel(c,R_TURBULENCE_MODEL_NONE,3);
    model.getSurface(2).removeBoundaryCondition(R_BOUNDARY_CONDITION_WALL);
    QVERIFY2(runSolver(model,errorMessage,warnings),qPrintable(errorMessage));
    QVERIFY(warnings.filter("Reynolds number").isEmpty());
}

QTEST_APPLESS_MAIN(TestSolverFluidTurbulence)

#include "tst_solver_fluid_turbulence.moc"
