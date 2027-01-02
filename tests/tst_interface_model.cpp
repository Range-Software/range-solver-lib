#include <QTest>

#include <cmath>
#include <functional>
#include <memory>
#include <numeric>

#include "rinterfacemodel.h"
#include "turbulent_flow_models.h"

using TurbulentFlowModels::addHexahedron;
using TurbulentFlowModels::position;

class TestInterfaceModel : public QObject
{
    Q_OBJECT

private slots:

    void slottedDisc();
    void dropReturns();
    void layerLeavesThroughOutlet();
    void fluidAtRestDoesNotMove();
    void repeatedPassesStartFromTheSameValues();
    void volumeIsKeptInInaccurateFlow();
    void wholeFluidStaysWhole();
    void elementsSetNodes();
    void otherElementsAreRefused();
    void curvatureOfDrop_data();
    void curvatureOfDrop();
    void curvatureAtWall_data();
    void curvatureAtWall();
    void curvatureOfRoundDropOnWall_data();
    void curvatureOfRoundDropOnWall();
};

namespace
{

//! Box from (0,0,0) divided to cubes, each of them to six tetrahedra.
class Box
{

    public:

        uint n[3];
        double size;
        RModel model;
        RBVector computableElements;
        std::vector<std::unique_ptr<RElementShapeDerivation>> derivations;
        std::vector<RElementShapeDerivation *> shapeDerivations;
        RSolverCartesianVector<RRVector> velocity;
        RBVector fixedNodes;

        Box(uint nx, uint ny, uint nz, double elementSize)
            : n{nx,ny,nz}
            , size(elementSize)
        {
            this->model.setNNodes((nx+1)*(ny+1)*(nz+1));
            for (uint k=0;k<=nz;k++)
            {
                for (uint j=0;j<=ny;j++)
                {
                    for (uint i=0;i<=nx;i++)
                    {
                        this->model.getNode(this->node(i,j,k)).set(i*size,j*size,k*size);
                    }
                }
            }
            for (uint k=0;k<nz;k++)
            {
                for (uint j=0;j<ny;j++)
                {
                    for (uint i=0;i<nx;i++)
                    {
                        addHexahedron(this->model,{ node(i,j,k),node(i+1,j,k),node(i+1,j+1,k),node(i,j+1,k),
                                                    node(i,j,k+1),node(i+1,j,k+1),node(i+1,j+1,k+1),node(i,j+1,k+1) });
                    }
                }
            }
            this->computableElements = RBVector(this->model.getNElements(),true);
            for (uint i=0;i<this->model.getNElements();i++)
            {
                this->derivations.push_back(std::make_unique<RElementShapeDerivation>(this->model.getElement(i),this->model.getNodes(),R_PROBLEM_FLUID));
                this->shapeDerivations.push_back(this->derivations.back().get());
            }
            this->fixedNodes = RBVector(this->model.getNNodes(),false);
            this->setVelocity([](const RR3Vector &) { return RR3Vector(0.0,0.0,0.0); });
        }

        uint node(uint i, uint j, uint k) const
        {
            return i + (this->n[0]+1)*(j + (this->n[1]+1)*k);
        }

        void setVelocity(const std::function<RR3Vector(const RR3Vector &)> &function)
        {
            const uint nn = this->model.getNNodes();
            this->velocity.x.resize(nn);
            this->velocity.y.resize(nn);
            this->velocity.z.resize(nn);
            for (uint i=0;i<nn;i++)
            {
                const RR3Vector v = function(position(this->model,i));
                this->velocity.x[i] = v[0];
                this->velocity.y[i] = v[1];
                this->velocity.z[i] = v[2];
            }
        }

        RRVector values(const std::function<double(const RR3Vector &)> &function) const
        {
            RRVector result(this->model.getNNodes());
            for (uint i=0;i<result.size();i++)
            {
                result[i] = function(position(this->model,i));
            }
            return result;
        }

        RInterfaceModel::Flow flow() const
        {
            return { this->model, this->computableElements, this->shapeDerivations, this->velocity };
        }

        double volume() const
        {
            return this->n[0]*this->n[1]*this->n[2]*this->size*this->size*this->size;
        }

};

//! Interface with its equilibrium profile, positive distance is inside.
double profile(double distance, double elementSize)
{
    return 1.0 / (1.0 + std::exp(-distance / (RInterfaceModel::defaultThickness * elementSize)));
}

bool isBounded(const RRVector &values)
{
    for (uint i=0;i<values.size();i++)
    {
        if (!(values[i] >= 0.0 && values[i] <= 1.0))
        {
            return false;
        }
    }
    return true;
}

double meanDifference(const RRVector &a, const RRVector &b)
{
    double sum = 0.0;
    for (uint i=0;i<a.size();i++)
    {
        sum += std::fabs(a[i] - b[i]);
    }
    return sum / double(a.size());
}

}

//! Disc of Zalesak, one turn. The slot is five elements wide, the interface three.
void TestInterfaceModel::slottedDisc()
{
    const uint n = 100;
    const double h = 1.0 / n;
    Box box(n,n,1,h);
    box.setVelocity([](const RR3Vector &x) { return RR3Vector(0.5 - x[1],x[0] - 0.5,0.0); });

    const RRVector start = box.values([](const RR3Vector &x)
    {
        const bool disc = std::hypot(x[0] - 0.5,x[1] - 0.75) < 0.15;
        const bool slot = std::fabs(x[0] - 0.5) < 0.025 && x[1] < 0.85;
        return (disc && !slot) ? 1.0 : 0.0;
    });

    // Only the second fluid enters through sides of the box.
    for (uint i=0;i<start.size();i++)
    {
        const RR3Vector x = position(box.model,i);
        box.fixedNodes[i] = std::max(std::fabs(x[0] - 0.5),std::fabs(x[1] - 0.5)) > 0.5 - 0.5*h;
    }

    RInterfaceModel interfaceModel;
    interfaceModel.setNodeFraction(start);
    const double volume = interfaceModel.findVolume(box.flow());

    const uint nSteps = 100;
    for (uint i=0;i<nSteps;i++)
    {
        interfaceModel.startTimeStep();
        interfaceModel.solve(box.flow(),2.0 * RConstants::pi / nSteps,box.fixedNodes);
    }

    const RRVector &end = interfaceModel.getNodeFraction();
    QVERIFY(isBounded(end));
    const double change = std::fabs(interfaceModel.findVolume(box.flow()) / volume - 1.0);
    // Share of the disc which is misplaced
    const double error = meanDifference(start,end) * double(start.size()) / std::accumulate(&start[0],&start[0]+start.size(),0.0);
    const double inside = end[box.node(41,76,0)];
    const double slot = end[box.node(50,72,0)];
    qInfo("volume change %g, misplaced %g, inside %g, slot %g",change,error,inside,slot);
    QVERIFY2(change < 1.0e-10,qPrintable(QString::number(change)));
    QVERIFY2(error < 0.25,qPrintable(QString::number(error)));
    QVERIFY2(inside > 0.9,qPrintable(QString::number(inside)));
    QVERIFY2(slot < 0.1,qPrintable(QString::number(slot)));
}

//! Drop in space is carried away and back.
void TestInterfaceModel::dropReturns()
{
    const uint n = 20;
    const double h = 1.0 / n;
    Box box(n,n,n,h);

    const RRVector start = box.values([h](const RR3Vector &x)
    {
        return profile(0.2 - std::sqrt(std::pow(x[0]-0.35,2) + std::pow(x[1]-0.35,2) + std::pow(x[2]-0.35,2)),h);
    });
    RInterfaceModel interfaceModel;
    interfaceModel.setNodeFraction(start);
    const double volume = interfaceModel.findVolume(box.flow());

    for (double direction : {1.0,-1.0})
    {
        box.setVelocity([direction](const RR3Vector &) { return RR3Vector(0.3*direction,0.3*direction,0.3*direction); });
        for (uint i=0;i<10;i++)
        {
            interfaceModel.startTimeStep();
            interfaceModel.solve(box.flow(),0.1,box.fixedNodes);
        }
        if (direction > 0.0)
        {
            const RRVector moved = box.values([h](const RR3Vector &x)
            {
                return profile(0.2 - std::sqrt(std::pow(x[0]-0.65,2) + std::pow(x[1]-0.65,2) + std::pow(x[2]-0.65,2)),h);
            });
            const double error = meanDifference(moved,interfaceModel.getNodeFraction()) / volume;
            qInfo("error after the way there %g",error);
            QVERIFY2(error < 0.2,qPrintable(QString::number(error)));
        }
    }

    const double error = meanDifference(start,interfaceModel.getNodeFraction()) / volume;
    const double change = std::fabs(interfaceModel.findVolume(box.flow()) / volume - 1.0);
    qInfo("error after return %g, volume change %g",error,change);
    QVERIFY(isBounded(interfaceModel.getNodeFraction()));
    QVERIFY2(error < 0.2,qPrintable(QString::number(error)));
    QVERIFY2(change < 0.01,qPrintable(QString::number(change)));
}

//! The first fluid is pushed out by the second one which enters at X = 0.
void TestInterfaceModel::layerLeavesThroughOutlet()
{
    const uint n = 40;
    const double h = 1.0 / n;
    Box box(n,4,1,h);
    box.setVelocity([](const RR3Vector &) { return RR3Vector(1.0,0.0,0.0); });

    RRVector start = box.values([h](const RR3Vector &x) { return profile(x[0] - 0.3,h); });
    for (uint i=0;i<start.size();i++)
    {
        if (position(box.model,i)[0] < 0.5*h)
        {
            start[i] = 0.0;
            box.fixedNodes[i] = true;
        }
    }
    RInterfaceModel interfaceModel;
    interfaceModel.setNodeFraction(start);
    const double area = box.volume();

    for (uint i=1;i<=12;i++)
    {
        interfaceModel.startTimeStep();
        interfaceModel.solve(box.flow(),0.1,box.fixedNodes);
        QVERIFY(isBounded(interfaceModel.getNodeFraction()));
        // Volume under the profile of the interface
        const double thickness = interfaceModel.getThickness() * h;
        const double expected = thickness * std::log(1.0 + std::exp((0.7 - 0.1*i) / thickness));
        const double computed = interfaceModel.findVolume(box.flow()) / area;
        QVERIFY2(std::fabs(computed - expected) < 0.005,qPrintable(QString("step %1: %2, expected %3").arg(i).arg(computed).arg(expected)));
    }
}

void TestInterfaceModel::fluidAtRestDoesNotMove()
{
    Box box(10,10,1,0.1);
    const RRVector start = box.values([](const RR3Vector &x) { return x[1] < 0.45 ? 1.0 : 0.0; });
    RInterfaceModel interfaceModel;
    interfaceModel.setNodeFraction(start);
    interfaceModel.solve(box.flow(),100.0,box.fixedNodes);
    QCOMPARE(meanDifference(start,interfaceModel.getNodeFraction()),0.0);
    QCOMPARE(interfaceModel.getConvergence(),0.0);
}

void TestInterfaceModel::repeatedPassesStartFromTheSameValues()
{
    Box box(20,20,1,0.05);
    box.setVelocity([](const RR3Vector &x) { return RR3Vector(0.5 - x[1],x[0] - 0.5,0.0); });
    RInterfaceModel interfaceModel;
    interfaceModel.setNodeFraction(box.values([](const RR3Vector &x) { return profile(0.2 - std::hypot(x[0]-0.5,x[1]-0.7),0.05); }));

    interfaceModel.solve(box.flow(),0.5,box.fixedNodes);
    const RRVector first = interfaceModel.getNodeFraction();
    QVERIFY(interfaceModel.getNSubsteps() > 1);
    QVERIFY(interfaceModel.getConvergence() > 0.1);

    interfaceModel.solve(box.flow(),0.5,box.fixedNodes);
    QCOMPARE(meanDifference(first,interfaceModel.getNodeFraction()),0.0);
    QCOMPARE(interfaceModel.getConvergence(),0.0);

    interfaceModel.startTimeStep();
    interfaceModel.solve(box.flow(),0.5,box.fixedNodes);
    QVERIFY(meanDifference(first,interfaceModel.getNodeFraction()) > 0.01);
}

//! Nothing crosses walls of a closed box, but the flow is not free of divergence
//! inside, as a computed one never is.
void TestInterfaceModel::volumeIsKeptInInaccurateFlow()
{
    Box box(20,20,1,0.05);
    box.setVelocity([](const RR3Vector &x)
    {
        return RR3Vector(std::sin(RConstants::pi*x[0]) * std::cos(RConstants::pi*x[1]),
                         -0.9 * std::cos(RConstants::pi*x[0]) * std::sin(RConstants::pi*x[1]),0.0);
    });
    RInterfaceModel interfaceModel;
    interfaceModel.setNodeFraction(box.values([](const RR3Vector &x) { return profile(0.2 - std::hypot(x[0]-0.5,x[1]-0.7),0.05); }));
    const double volume = interfaceModel.findVolume(box.flow());
    for (uint i=0;i<10;i++)
    {
        interfaceModel.startTimeStep();
        interfaceModel.solve(box.flow(),0.1,box.fixedNodes);
    }
    QVERIFY(isBounded(interfaceModel.getNodeFraction()));
    const double change = std::fabs(interfaceModel.findVolume(box.flow()) / volume - 1.0);
    QVERIFY2(change < 1.0e-10,qPrintable(QString::number(change)));
}

//! Without an interface there is nothing to move, also when inflow and outflow differ.
void TestInterfaceModel::wholeFluidStaysWhole()
{
    Box box(10,5,1,0.1);
    box.setVelocity([](const RR3Vector &x) { return RR3Vector(1.0 - 0.2*x[0],0.0,0.0); });
    for (double value : {0.0,1.0})
    {
        RInterfaceModel interfaceModel;
        const RRVector start = box.values([value](const RR3Vector &) { return value; });
        interfaceModel.setNodeFraction(start);
        interfaceModel.solve(box.flow(),1.0,box.fixedNodes);
        QVERIFY(meanDifference(start,interfaceModel.getNodeFraction()) < 1.0e-12);
    }
}

void TestInterfaceModel::elementsSetNodes()
{
    Box box(4,2,1,0.25);
    RRVector elementFraction(box.model.getNElements());
    for (uint i=0;i<elementFraction.size();i++)
    {
        // Six tetrahedra in each cube, four cubes in a row
        elementFraction[i] = ((i / 6) % 4 < 2) ? 1.0 : 0.0;
    }
    RInterfaceModel interfaceModel;
    interfaceModel.initialize(box.flow(),elementFraction);
    QVERIFY(std::fabs(interfaceModel.findVolume(box.flow()) - 0.5*box.volume()) < 1.0e-12);
    const RRVector &fraction = interfaceModel.getNodeFraction();
    QCOMPARE(fraction[box.node(1,1,0)],1.0);
    QCOMPARE(fraction[box.node(3,1,0)],0.0);
    QVERIFY(fraction[box.node(2,1,0)] > 0.0 && fraction[box.node(2,1,0)] < 1.0);
}

void TestInterfaceModel::otherElementsAreRefused()
{
    Box box(1,1,1,1.0);
    RElement element(R_ELEMENT_HEXA1);
    for (uint i=0;i<8;i++)
    {
        element.setNodeId(i,i);
    }
    box.model.addElement(element,true,0);
    box.computableElements = RBVector(box.model.getNElements(),true);
    box.shapeDerivations.push_back(nullptr);
    RInterfaceModel interfaceModel;
    QVERIFY_THROWS_EXCEPTION(RError,interfaceModel.findVolume(box.flow()));
}

void TestInterfaceModel::curvatureOfDrop_data()
{
    QTest::addColumn<double>("middleShare");
    QTest::addColumn<bool>("sphere");
    QTest::addColumn<double>("radius");
    QTest::addColumn<double>("tolerance");

    // Radius in elements. The error falls with its square.
    for (double radius : { 3.0, 5.0, 8.0, 12.0 })
    {
        for (double middleShare : { 0.0, 0.5 })
        {
            // Crossings with edges are found by linear interpolation. Its error does not
            // fall faster than curvature itself.
            const double tolerance = std::max(1.25 / (radius*radius),(middleShare > 0.0) ? 0.02 : 0.0);
            QTest::addRow("cylinder %g, middle share %g",radius,middleShare) << middleShare << false << radius << tolerance;
            QTest::addRow("sphere %g, middle share %g",radius,middleShare) << middleShare << true << radius << tolerance;
        }
    }
}

void TestInterfaceModel::curvatureOfDrop()
{
    QFETCH(double,middleShare);
    QFETCH(bool,sphere);
    QFETCH(double,radius);
    QFETCH(double,tolerance);

    // A quarter or an eighth of the drop, its planes of symmetry are walls.
    const uint n = uint(radius) + 5;
    const double h = 0.01;
    Box box(n,n,sphere ? n : 1,h);
    std::vector<RInterfaceModel::Wall> walls;
    for (uint i=0;i<box.model.getNNodes();i++)
    {
        const RR3Vector x = position(box.model,i);
        for (uint k=0;k<3;k++)
        {
            if (x[k] < 0.5*h || (k == 2 && !sphere))
            {
                RR3Vector normal(0.0,0.0,0.0);
                normal[k] = 1.0;
                normal *= (x[k] < 0.5*h) ? -1.0 : 1.0;
                walls.push_back({i,normal,0.0});
            }
        }
    }
    const auto distance = [&](const RR3Vector &x) { return radius*h - std::sqrt(x[0]*x[0] + x[1]*x[1] + (sphere ? x[2]*x[2] : 0.0)); };
    RInterfaceModel model;
    model.setWalls(walls,box.model.getNNodes());

    model.setNodeFraction(box.values([&](const RR3Vector &x) { return profile(distance(x),h); }));
    RRVector curvature;
    model.findCurvature(box.flow(),middleShare,curvature);
    RRVector stepCurvature;
    // As at the beginning of an analysis, where elements are full of one of the fluids.
    // Their steps are a part of the shape, so curvature is right only on average.
    RRVector elementFraction(box.model.getNElements());
    for (uint i=0;i<box.model.getNElements();i++)
    {
        const RElement &rElement = box.model.getElement(i);
        RR3Vector center(0.0,0.0,0.0);
        for (uint j=0;j<rElement.size();j++)
        {
            const RR3Vector x = position(box.model,rElement.getNodeId(j));
            for (uint k=0;k<3;k++)
            {
                center[k] += x[k] / double(rElement.size());
            }
        }
        elementFraction[i] = (distance(center) > 0.0) ? 1.0 : 0.0;
    }
    model.formProfile(box.flow(),elementFraction);
    model.findCurvature(box.flow(),middleShare,stepCurvature);

    const double expected = (sphere ? 2.0 : 1.0) / (radius*h);
    double maxError = 0.0;
    double stepMean = 0.0;
    uint count = 0;
    for (uint i=0;i<curvature.size();i++)
    {
        if (std::fabs(distance(position(box.model,i))) < 1.5*h)
        {
            maxError = std::max(maxError,std::fabs(curvature[i]/expected - 1.0));
            stepMean += stepCurvature[i]/expected - 1.0;
            count++;
        }
    }
    qInfo("largest error %g, mean error of a drop with steps %g",maxError,stepMean/count);
    QCOMPARE_LT(maxError,tolerance);
    QCOMPARE_LT(std::fabs(stepMean/count),0.25);
}

void TestInterfaceModel::curvatureAtWall_data()
{
    QTest::addColumn<double>("middleShare");
    QTest::addColumn<double>("angle");
    QTest::addColumn<double>("radius");

    for (double angle : { 30.0, 45.0, 60.0, 90.0, 120.0, 135.0, 150.0 })
    {
        // Radius in elements, zero for a flat interface.
        for (double radius : { 0.0, 8.0 })
        {
            for (double middleShare : { 0.0, 0.5 })
            {
                QTest::addRow("%g degrees, radius %g, middle share %g",angle,radius,middleShare) << middleShare << angle << radius;
            }
        }
    }
}

//! Interface which has its contact angle at the wall x = 0 has the same curvature there
//! as elsewhere.
void TestInterfaceModel::curvatureAtWall()
{
    QFETCH(double,middleShare);
    QFETCH(double,angle);
    QFETCH(double,radius);

    const uint n = 20;
    const double h = 0.01;
    Box box(n,n,1,h);
    const double cosAngle = std::cos(angle * std::acos(-1.0) / 180.0);
    const double sinAngle = std::sin(angle * std::acos(-1.0) / 180.0);
    std::vector<RInterfaceModel::Wall> walls;
    for (uint i=0;i<box.model.getNNodes();i++)
    {
        const RR3Vector x = position(box.model,i);
        walls.push_back({i,RR3Vector(0.0,0.0,(x[2] < 0.5*h) ? -1.0 : 1.0),0.0});
        if (x[0] < 0.5*h)
        {
            walls.push_back({i,RR3Vector(-1.0,0.0,0.0),cosAngle});
        }
    }
    // It passes through the middle of the wall. The first fluid is below.
    const auto distance = [&](const RR3Vector &x)
    {
        const double y = x[1] - 0.5*n*h;
        if (radius == 0.0)
        {
            return -cosAngle*x[0] - sinAngle*y;
        }
        return radius*h - std::hypot(x[0] + radius*h*cosAngle,y + radius*h*sinAngle);
    };
    RInterfaceModel model;
    model.setWalls(walls,box.model.getNNodes());
    model.setNodeFraction(box.values([&](const RR3Vector &x) { return profile(distance(x),h); }));
    RRVector curvature;
    model.findCurvature(box.flow(),middleShare,curvature);

    const double expected = (radius == 0.0) ? 0.0 : 1.0 / (radius*h);
    double maxError = 0.0;
    for (uint i=0;i<curvature.size();i++)
    {
        const RR3Vector x = position(box.model,i);
        if (std::fabs(distance(x)) < 1.5*h && x[0] < 3.5*h && std::fabs(x[1] - 0.5*n*h) < 5.0*h)
        {
            maxError = std::max(maxError,std::fabs(curvature[i] - expected)*h);
        }
    }
    qInfo("largest error %g of 1/h",maxError);
    QCOMPARE_LT(maxError,0.02);
}

void TestInterfaceModel::curvatureOfRoundDropOnWall_data()
{
    QTest::addColumn<double>("middleShare");
    QTest::addColumn<double>("angle");

    for (double angle : { 30.0, 60.0, 90.0, 120.0 })
    {
        for (double middleShare : { 0.0, 0.5 })
        {
            QTest::addRow("%g degrees, middle share %g",angle,middleShare) << middleShare << angle;
        }
    }
}

//! Quarter of a round drop on the wall y = 0. Planes x = 0 and z = 0 are planes of symmetry.
void TestInterfaceModel::curvatureOfRoundDropOnWall()
{
    QFETCH(double,middleShare);
    QFETCH(double,angle);

    const double h = 0.01;
    const double cosAngle = std::cos(angle * std::acos(-1.0) / 180.0);
    const double sinAngle = std::sin(angle * std::acos(-1.0) / 180.0);
    // The widest part of the drop has a radius of 8 elements.
    const double radius = 8.0 * h / ((angle > 90.0) ? 1.0 : sinAngle);
    const uint n = 12;
    const uint ny = uint(radius * (1.0 - cosAngle) / h) + 4;
    Box box(n,ny,n,h);
    std::vector<RInterfaceModel::Wall> walls;
    for (uint i=0;i<box.model.getNNodes();i++)
    {
        const RR3Vector x = position(box.model,i);
        if (x[0] < 0.5*h)
        {
            walls.push_back({i,RR3Vector(-1.0,0.0,0.0),0.0});
        }
        if (x[1] < 0.5*h)
        {
            walls.push_back({i,RR3Vector(0.0,-1.0,0.0),cosAngle});
        }
        if (x[2] < 0.5*h)
        {
            walls.push_back({i,RR3Vector(0.0,0.0,-1.0),0.0});
        }
    }
    const auto distance = [&](const RR3Vector &x)
    {
        return radius - std::sqrt(x[0]*x[0] + std::pow(x[1] + radius*cosAngle,2) + x[2]*x[2]);
    };
    RInterfaceModel model;
    model.setWalls(walls,box.model.getNNodes());
    model.setNodeFraction(box.values([&](const RR3Vector &x) { return profile(distance(x),h); }));
    RRVector curvature;
    model.findCurvature(box.flow(),middleShare,curvature);

    double maxError = 0.0;
    for (uint i=0;i<curvature.size();i++)
    {
        if (std::fabs(distance(position(box.model,i))) < h)
        {
            maxError = std::max(maxError,std::fabs(curvature[i]*radius/2.0 - 1.0));
        }
    }
    qInfo("largest error %g %%",100.0*maxError);
    QCOMPARE_LT(maxError,0.06);
}

QTEST_APPLESS_MAIN(TestInterfaceModel)

#include "tst_interface_model.moc"
