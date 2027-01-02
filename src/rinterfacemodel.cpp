#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>

#include "rinterfacemodel.h"
#include "rwalldistance.h"

//! Share of the longest time step for which upwinded advection is bounded.
static const double courantNumber = 0.5;
//! Iterations of the consistent mass matrix.
static const uint nMassIterations = 3;
//! Share of the longest stable step of sharpening.
static const double sharpeningSafety = 0.5;
static const uint maxVolumeIterations = 20;
//! Curvature is found on nodes where volume fraction is at least this far from
//! both fluids, and spread to nodes around them.
static const double minCurvatureFraction = 0.02;
static const uint nCurvatureSpreads = 3;
//! Weight of the contact angle relative to all nodes the curvature is found from.
static const double contactWeight = 10.0;
//! Weight of points on a wall with a contact angle relative to other points.
static const double wallPointWeight = 0.1;
//! Smallest number of edges crossed by the interface its curvature can be found from.
static const uint minCrossings = 10;
//! Distance from the interface in elements up to which its crossings with edges are used.
static const double maxCrossingDistance = 1.5;
//! Difference between both ways to find curvature, in 1/h, from which the one which uses only
//! the middle of the interface loses its weight.
static const double curvatureDifference = 0.15;

//! Solve system of N equations with a symmetric positive matrix. Right side is in the last
//! column. Return false if the matrix is singular.
template<uint N>
static bool solveSymmetric(double (&A)[N][N+1], double (&x)[N])
{
    for (uint i=0;i<N;i++)
    {
        if (!(A[i][i] > 0.0))
        {
            return false;
        }
        for (uint j=i+1;j<N;j++)
        {
            const double share = A[j][i] / A[i][i];
            for (uint k=i;k<=N;k++)
            {
                A[j][k] -= share * A[i][k];
            }
        }
    }
    for (uint i=N;i-->0;)
    {
        x[i] = A[i][N];
        for (uint j=i+1;j<N;j++)
        {
            x[i] -= A[i][j] * x[j];
        }
        x[i] /= A[i][i];
    }
    return true;
}

const double RInterfaceModel::defaultThickness = 0.5;

static const uint edgeNodes[6][2] = { {0,1}, {0,2}, {0,3}, {1,2}, {1,3}, {2,3} };

RInterfaceModel::RInterfaceModel()
    : thickness(RInterfaceModel::defaultThickness)
    , nMeshNodes(0)
    , meshReady(false)
    , convergence(1.0)
    , nSubsteps(0)
{

}

void RInterfaceModel::setNodeFraction(const RRVector &nodeFraction)
{
    this->nodeFraction = nodeFraction;
    for (uint i=0;i<this->nodeFraction.size();i++)
    {
        this->nodeFraction[i] = std::clamp(this->nodeFraction[i],0.0,1.0);
    }
    this->convergence = 1.0;
    this->startTimeStep();
}

void RInterfaceModel::initialize(const Flow &flow, const RRVector &elementFraction)
{
    this->buildMesh(flow);

    // Nodes between the fluids are in the middle of the interface. Shares by volume of
    // elements would differ from node to node and a flat interface would start wavy.
    const uint nn = this->nMeshNodes;
    std::vector<double> lower(nn,1.0);
    std::vector<double> upper(nn,0.0);
    double volume = 0.0;
    uint position = 0;
    for (uint i=0;i<flow.rModel.getNElements();i++)
    {
        if (!flow.computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(flow.rModel.getElement(i).getType()))
        {
            continue;
        }
        const Tetrahedron &t = this->tetrahedra[position++];
        volume += t.volume * elementFraction[i];
        for (uint n : t.nodes)
        {
            lower[n] = std::min(lower[n],elementFraction[i]);
            upper[n] = std::max(upper[n],elementFraction[i]);
        }
    }

    std::vector<double> fraction(nn,0.0);
    for (uint i=0;i<nn;i++)
    {
        if (this->nodeVolume[i] > 0.0)
        {
            fraction[i] = 0.5 * (lower[i] + upper[i]);
        }
    }
    this->correctVolume(volume,RBVector(nn,false),fraction);

    RRVector values(nn);
    for (uint i=0;i<nn;i++)
    {
        values[i] = fraction[i];
    }
    this->setNodeFraction(values);
}

void RInterfaceModel::formProfile(const Flow &flow, const RRVector &elementFraction)
{
    this->buildMesh(flow);
    const uint nn = this->nMeshNodes;

    // Faces between the fluids belong to two tetrahedra with different fractions.
    typedef struct { std::array<uint,3> nodes; double fraction; } Face;
    std::vector<Face> faces;
    faces.reserve(4*this->tetrahedra.size());
    std::vector<double> lower(nn,1.0);
    std::vector<double> upper(nn,0.0);
    double volume = 0.0;
    uint position = 0;
    for (uint i=0;i<flow.rModel.getNElements();i++)
    {
        if (!flow.computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(flow.rModel.getElement(i).getType()))
        {
            continue;
        }
        const Tetrahedron &t = this->tetrahedra[position++];
        volume += t.volume * elementFraction[i];
        for (uint j=0;j<4;j++)
        {
            lower[t.nodes[j]] = std::min(lower[t.nodes[j]],elementFraction[i]);
            upper[t.nodes[j]] = std::max(upper[t.nodes[j]],elementFraction[i]);
            Face face = { { t.nodes[(j+1)%4], t.nodes[(j+2)%4], t.nodes[(j+3)%4] }, elementFraction[i] };
            std::sort(face.nodes.begin(),face.nodes.end());
            faces.push_back(face);
        }
    }
    std::sort(faces.begin(),faces.end(),[](const Face &a, const Face &b) { return a.nodes < b.nodes; });

    const std::vector<RNode> &nodes = flow.rModel.getNodes();
    const auto nodePosition = [&nodes](uint n) { return RR3Vector(nodes[n].getX(),nodes[n].getY(),nodes[n].getZ()); };
    RWallDistance interface;
    for (size_t i=1;i<faces.size();i++)
    {
        if (faces[i].nodes == faces[i-1].nodes && faces[i].fraction != faces[i-1].fraction)
        {
            interface.addTriangle(nodePosition(faces[i].nodes[0]),nodePosition(faces[i].nodes[1]),nodePosition(faces[i].nodes[2]));
        }
    }
    if (interface.isEmpty())
    {
        return;
    }
    interface.build();

    std::vector<double> fraction(nn,0.0);
#pragma omp parallel for default(shared)
    for (int64_t i=0;i<int64_t(nn);i++)
    {
        if (!(this->nodeVolume[i] > 0.0))
        {
            continue;
        }
        if (lower[i] != upper[i])
        {
            fraction[i] = 0.5;
            continue;
        }
        const double distance = interface.findDistance(nodePosition(uint(i))) / (this->thickness * this->nodeSize[i]);
        fraction[i] = 1.0 / (1.0 + std::exp((lower[i] > 0.5) ? -distance : distance));
    }
    this->correctVolume(volume,RBVector(nn,false),fraction);

    RRVector values(nn);
    for (uint i=0;i<nn;i++)
    {
        values[i] = fraction[i];
    }
    this->setNodeFraction(values);
}

void RInterfaceModel::setThickness(double thickness)
{
    R_ERROR_ASSERT(thickness > 0.0);
    this->thickness = thickness;
}

void RInterfaceModel::meshChanged()
{
    this->meshReady = false;
}

void RInterfaceModel::startTimeStep()
{
    this->nodeFractionOld = this->nodeFraction;
}

void RInterfaceModel::solve(const Flow &flow, double timeStepSize, const RBVector &fixedNodes)
{
    this->solve(flow,timeStepSize,fixedNodes,this->nodeFractionOld);
}

void RInterfaceModel::solve(const Flow &flow, double timeStepSize, const RBVector &fixedNodes, const RRVector &fixedFraction)
{
    this->buildMesh(flow);

    const uint nn = this->nMeshNodes;
    R_ERROR_ASSERT(this->nodeFractionOld.size() == nn && fixedNodes.size() == nn && fixedFraction.size() == nn);

    const double maxStep = courantNumber * this->buildAdvection(flow);
    this->nSubsteps = std::max(1u,uint(std::ceil(timeStepSize / maxStep)));
    const double dt = timeStepSize / double(this->nSubsteps);

    // The interface is sharpened as fast as the flow can smear it. Nothing moves in
    // a fluid at rest.
    const RSolverCartesianVector<RRVector> &velocity = flow.getNodeInterfaceVelocity();
    double maxSpeed = 0.0;
    for (const Tetrahedron &t : this->tetrahedra)
    {
        for (uint n : t.nodes)
        {
            maxSpeed = std::max(maxSpeed,RR3Vector(velocity.x[n],velocity.y[n],velocity.z[n]).length());
        }
    }
    const double sharpening = maxSpeed * dt;
    const uint nSharpenings = (sharpening > 0.0) ? uint(std::ceil(sharpening / (sharpeningSafety * this->findMaxSharpeningStep()))) : 0;

    std::vector<double> fraction(nn);
    for (uint i=0;i<nn;i++)
    {
        fraction[i] = fixedNodes[i] ? fixedFraction[i] : this->nodeFractionOld[i];
    }
    double volume = this->findVolume(fraction);

    std::vector<double> stage;
    for (uint step=0;step<this->nSubsteps && maxSpeed > 0.0;step++)
    {
        // Runge-Kutta method of third order. Every stage is a mean of bounded
        // values, so the result is bounded too.
        stage = fraction;
        double rate = this->findVolumeRate(flow,stage) / 6.0;
        this->advect(dt,fixedNodes,stage);

        rate += this->findVolumeRate(flow,stage) / 6.0;
        this->advect(dt,fixedNodes,stage);
        for (uint i=0;i<nn;i++)
        {
            stage[i] = 0.75 * fraction[i] + 0.25 * stage[i];
        }

        rate += this->findVolumeRate(flow,stage) * 2.0 / 3.0;
        this->advect(dt,fixedNodes,stage);
        for (uint i=0;i<nn;i++)
        {
            fraction[i] = fraction[i] / 3.0 + stage[i] * 2.0 / 3.0;
        }
        volume += rate * dt;

        for (uint i=0;i<nSharpenings;i++)
        {
            this->sharpen(sharpening / double(nSharpenings),fixedNodes,fraction);
        }
        this->correctVolume(volume,fixedNodes,fraction);
    }

    this->convergence = 0.0;
    for (uint i=0;i<nn;i++)
    {
        this->convergence = std::max(this->convergence,std::fabs(fraction[i] - this->nodeFraction[i]));
        this->nodeFraction[i] = fraction[i];
    }
}

double RInterfaceModel::findVolume(const Flow &flow)
{
    this->buildMesh(flow);
    double volume = 0.0;
    for (uint i=0;i<this->nMeshNodes;i++)
    {
        volume += this->nodeVolume[i] * this->nodeFraction[i];
    }
    return volume;
}

void RInterfaceModel::buildMesh(const Flow &flow)
{
    if (this->meshReady && this->nMeshNodes == flow.rModel.getNNodes())
    {
        return;
    }

    this->nMeshNodes = flow.rModel.getNNodes();
    this->tetrahedra.clear();
    this->edges.clear();
    this->nodeVolume.assign(this->nMeshNodes,0.0);

    // Edges are found as sorted pairs of nodes, each with its place in an element.
    typedef struct { uint n1; uint n2; size_t position; } Pair;
    std::vector<Pair> pairs;

    for (uint i=0;i<flow.rModel.getNElements();i++)
    {
        const RElement &rElement = flow.rModel.getElement(i);
        if (!flow.computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            continue;
        }
        if (rElement.getType() != R_ELEMENT_TETRA1)
        {
            throw RError(RError::Type::Application,R_ERROR_REF,
                         "Interface of two fluids can not be tracked in elements of type \'%s\'.",
                         RElement::getName(rElement.getType()).toUtf8().constData());
        }

        Tetrahedron t;
        t.volume = 0.0;
        for (uint intPoint=0;intPoint<RElement::getNIntegrationPoints(rElement.getType());intPoint++)
        {
            t.volume += flow.shapeDerivations[i]->getJacobian(intPoint)
                      * RElement::getShapeFunction(rElement.getType(),intPoint).getW();
        }
        t.size = std::cbrt(6.0 * t.volume);
        const RRMatrix &B = flow.shapeDerivations[i]->getDerivative(0);
        for (uint m=0;m<4;m++)
        {
            t.nodes[m] = rElement.getNodeId(m);
            this->nodeVolume[t.nodes[m]] += 0.25 * t.volume;
            for (uint k=0;k<3;k++)
            {
                t.B[m][k] = B[m][k];
            }
        }
        for (uint e=0;e<6;e++)
        {
            const uint n1 = t.nodes[edgeNodes[e][0]];
            const uint n2 = t.nodes[edgeNodes[e][1]];
            pairs.push_back({std::min(n1,n2),std::max(n1,n2),6*this->tetrahedra.size()+e});
        }
        this->tetrahedra.push_back(t);
    }

    std::sort(pairs.begin(),pairs.end(),[](const Pair &a, const Pair &b)
    {
        return (a.n1 != b.n1) ? a.n1 < b.n1 : (a.n2 != b.n2) ? a.n2 < b.n2 : a.position < b.position;
    });
    for (const Pair &pair : pairs)
    {
        if (this->edges.empty() || this->edges.back().n1 != pair.n1 || this->edges.back().n2 != pair.n2)
        {
            this->edges.push_back({pair.n1,pair.n2,0.0,0.0,0.0,0.0});
        }
        Tetrahedron &t = this->tetrahedra[pair.position / 6];
        t.edges[pair.position % 6] = uint(this->edges.size() - 1);
        this->edges.back().mass += t.volume / 20.0;
    }

    this->nodeSize.assign(this->nMeshNodes,0.0);
    for (const Tetrahedron &t : this->tetrahedra)
    {
        for (uint n : t.nodes)
        {
            this->nodeSize[n] += 0.25 * t.volume * t.size / this->nodeVolume[n];
        }
    }

    this->neighborStart.assign(this->nMeshNodes+1,0);
    for (const Edge &edge : this->edges)
    {
        this->neighborStart[edge.n1+1]++;
        this->neighborStart[edge.n2+1]++;
    }
    std::partial_sum(this->neighborStart.begin(),this->neighborStart.end(),this->neighborStart.begin());
    this->neighbors.resize(this->neighborStart.back());
    std::vector<uint> position(this->neighborStart.begin(),this->neighborStart.end()-1);
    for (const Edge &edge : this->edges)
    {
        this->neighbors[position[edge.n1]++] = edge.n2;
        this->neighbors[position[edge.n2]++] = edge.n1;
    }

    this->meshReady = true;
}

void RInterfaceModel::setWalls(const std::vector<Wall> &walls, uint nNodes)
{
    this->wallStart.assign(nNodes+1,0);
    for (const Wall &wall : walls)
    {
        this->wallStart[wall.nodeID+1]++;
    }
    std::partial_sum(this->wallStart.begin(),this->wallStart.end(),this->wallStart.begin());
    this->walls.resize(walls.size());
    std::vector<uint> position(this->wallStart.begin(),this->wallStart.end()-1);
    for (const Wall &wall : walls)
    {
        this->walls[position[wall.nodeID]++] = wall;
    }
}

void RInterfaceModel::findCurvature(const Flow &flow, double middleShare, RRVector &nodeCurvature)
{
    R_ERROR_ASSERT(middleShare >= 0.0 && middleShare <= 1.0);
    this->buildMesh(flow);
    const uint nn = this->nMeshNodes;

    std::vector<double> fraction(nn);
    for (uint i=0;i<nn;i++)
    {
        fraction[i] = this->nodeFraction[i];
    }

    std::vector<double> curvature(nn,0.0);
    std::vector<double> weight(nn,0.0);
#pragma omp parallel for default(shared) schedule(dynamic,256)
    for (int64_t i=0;i<int64_t(nn);i++)
    {
        const double f = fraction[i];
        if (f > minCurvatureFraction && f < 1.0 - minCurvatureFraction &&
            this->fitCurvature(flow.rModel.getNodes(),fraction,uint(i),false,curvature[i]))
        {
            double middleCurvature = 0.0;
            if (middleShare > 0.0 && this->fitCurvature(flow.rModel.getNodes(),fraction,uint(i),true,middleCurvature))
            {
                // They differ a lot only where the interface is not smooth, as steps of elements
                // at the beginning of an analysis. Its middle then says nothing about curvature.
                const double difference = middleCurvature - curvature[i];
                const double ratio = difference * this->nodeSize[i] / curvatureDifference;
                curvature[i] += middleShare * difference / (1.0 + ratio*ratio);
            }
            weight[i] = std::pow(f * (1.0 - f),2);
        }
    }

    // Values in the middle of the interface are the best, others follow them.
    std::vector<double> sum;
    std::vector<double> sumWeight;
    for (uint spread=0;spread<nCurvatureSpreads;spread++)
    {
        sum.assign(nn,0.0);
        sumWeight.assign(nn,0.0);
        for (uint i=0;i<nn;i++)
        {
            sum[i] = weight[i] * curvature[i];
            sumWeight[i] = weight[i];
            for (uint j=this->neighborStart[i];j<this->neighborStart[i+1];j++)
            {
                const uint n = this->neighbors[j];
                sum[i] += weight[n] * curvature[n];
                sumWeight[i] += weight[n];
            }
        }
        for (uint i=0;i<nn;i++)
        {
            if (sumWeight[i] > 0.0)
            {
                curvature[i] = sum[i] / sumWeight[i];
                // Nodes which got a value only now must not change the others.
                weight[i] = std::max(weight[i],1.0e-6 * sumWeight[i]);
            }
        }
    }

    nodeCurvature.resize(nn);
    for (uint i=0;i<nn;i++)
    {
        nodeCurvature[i] = curvature[i];
    }
}

bool RInterfaceModel::fitCurvature(const std::vector<RNode> &nodes, const std::vector<double> &fraction, uint nodeID, bool middle, double &curvature) const
{
    // Points of the middle of the interface are moved by the shift along its normal.
    typedef struct { double x[3]; double distance; double weight; double shift[3]; } Point;

    const double size = this->nodeSize[nodeID];
    const double x0[3] = { nodes[nodeID].getX(), nodes[nodeID].getY(), nodes[nodeID].getZ() };

    // Nodes up to two edges away.
    std::vector<uint> stencil(1,nodeID);
    for (uint ring=0;ring<2;ring++)
    {
        const std::vector<uint> inner(stencil);
        for (uint n : inner)
        {
            stencil.insert(stencil.end(),this->neighbors.begin()+this->neighborStart[n],this->neighbors.begin()+this->neighborStart[n+1]);
        }
        std::sort(stencil.begin(),stencil.end());
        stencil.erase(std::unique(stencil.begin(),stencil.end()),stencil.end());
    }

    // Coordinates are relative to the node and to the element size.
    std::vector<Point> points;
    typedef struct { double normal[3]; double offset; double cosAngle; double weight; } Plane;
    std::vector<Plane> nodePlanes;
    for (uint n : stencil)
    {
        Point point;
        point.x[0] = (nodes[n].getX() - x0[0]) / size;
        point.x[1] = (nodes[n].getY() - x0[1]) / size;
        point.x[2] = (nodes[n].getZ() - x0[2]) / size;

        const double f = std::clamp(fraction[n],1.0e-3,1.0-1.0e-3);
        point.distance = std::log(f / (1.0 - f));
        point.weight = f * (1.0 - f);
        point.shift[0] = point.shift[1] = point.shift[2] = 0.0;
        points.push_back(point);

        if (this->wallStart.size() == size_t(this->nMeshNodes)+1)
        {
            for (uint i=this->wallStart[n];i<this->wallStart[n+1];i++)
            {
                const Wall &wall = this->walls[i];
                const double r2 = point.x[0]*point.x[0] + point.x[1]*point.x[1] + point.x[2]*point.x[2];
                nodePlanes.push_back({ { wall.normal[0], wall.normal[1], wall.normal[2] },
                                       wall.normal[0]*point.x[0] + wall.normal[1]*point.x[1] + wall.normal[2]*point.x[2],
                                       wall.cosAngle, std::exp(-0.5 * r2) });
            }
        }
    }

    if (middle)
    {
        // Normal and distance of the interface from a plane fitted to the nodes.
        double A[4][5] = {};
        for (const Point &point : points)
        {
            const double *x = point.x;
            const double weight = point.weight * std::exp(-0.5 * (x[0]*x[0] + x[1]*x[1] + x[2]*x[2]));
            const double basis[5] = { 1.0, x[0], x[1], x[2], point.distance };
            for (uint i=0;i<4;i++)
            {
                for (uint j=0;j<5;j++)
                {
                    A[i][j] += weight * basis[i] * basis[j];
                }
            }
        }
        const double regularization = 1.0e-6 * A[0][0];
        for (uint i=0;i<4;i++)
        {
            A[i][i] += regularization;
        }
        double a[4];
        if (!solveSymmetric<4>(A,a))
        {
            return false;
        }
        const double length = std::sqrt(a[1]*a[1] + a[2]*a[2] + a[3]*a[3]);
        if (!(length > 0.0) || std::fabs(a[0]) > maxCrossingDistance * length)
        {
            return false;
        }

        // Each crossing is three points along the normal. The fitted function is then the
        // height above the interface, which is quadratic when the interface is.
        std::vector<Point> crossings;
        for (size_t i=0;i<stencil.size();i++)
        {
            for (uint j=this->neighborStart[stencil[i]];j<this->neighborStart[stencil[i]+1];j++)
            {
                const auto neighbor = std::lower_bound(stencil.begin(),stencil.end(),this->neighbors[j]);
                if (this->neighbors[j] <= stencil[i] || neighbor == stencil.end() || *neighbor != this->neighbors[j])
                {
                    continue;
                }
                const Point &point1 = points[i];
                const Point &point2 = points[size_t(neighbor - stencil.begin())];
                if ((point1.distance >= 0.0) == (point2.distance >= 0.0))
                {
                    continue;
                }
                const double t = point1.distance / (point1.distance - point2.distance);
                for (double height : { -0.5, 0.0, 0.5 })
                {
                    Point crossing;
                    for (uint k=0;k<3;k++)
                    {
                        crossing.shift[k] = height * a[k+1] / length;
                        crossing.x[k] = (1.0 - t) * point1.x[k] + t * point2.x[k] + crossing.shift[k];
                    }
                    crossing.distance = height;
                    crossing.weight = 1.0;
                    crossings.push_back(crossing);
                }
            }
        }
        if (crossings.size() < 3 * minCrossings)
        {
            return false;
        }
        points.swap(crossings);
    }

    // Faces of the same wall make one plane, which is the one of the nearest face. Its angle
    // is the mean one where walls with different angles meet.
    std::stable_sort(nodePlanes.begin(),nodePlanes.end(),[](const Plane &a, const Plane &b) { return a.weight > b.weight; });
    std::vector<Plane> planes;
    for (const Plane &nodePlane : nodePlanes)
    {
        bool found = false;
        for (Plane &plane : planes)
        {
            const double product = plane.normal[0]*nodePlane.normal[0] + plane.normal[1]*nodePlane.normal[1] + plane.normal[2]*nodePlane.normal[2];
            if (product > 0.9 && std::fabs(nodePlane.offset - plane.offset) < 0.3)
            {
                plane.cosAngle = (plane.weight * plane.cosAngle + nodePlane.weight * nodePlane.cosAngle) / (plane.weight + nodePlane.weight);
                plane.weight += nodePlane.weight;
                found = true;
                break;
            }
        }
        if (!found)
        {
            planes.push_back(nodePlane);
        }
    }

    // Cosine of 90 degrees is not exactly zero.
    const auto isPerpendicular = [](const Plane &plane) { return std::fabs(plane.cosAngle) < 1.0e-3; };

    // All fluid near the edge of a moving drop has almost the same velocity, and the interface
    // keeps its old angle on the wall itself while it already has the right one next to it.
    // Points on the wall would therefore pull a drop too far.
    for (const Plane &plane : planes)
    {
        if (isPerpendicular(plane))
        {
            continue;
        }
        for (Point &point : points)
        {
            double offset = -plane.offset;
            for (uint k=0;k<3;k++)
            {
                offset += plane.normal[k] * (point.x[k] - point.shift[k]);
            }
            if (std::fabs(offset) < 0.1)
            {
                point.weight *= wallPointWeight;
            }
        }
    }

    // Mirrored points make the interface perpendicular to a wall. Other contact angles are
    // valid only where the interface touches the wall.
    const size_t nPoints = points.size();
    for (const Plane &plane : planes)
    {
        if (!isPerpendicular(plane))
        {
            continue;
        }
        for (size_t i=0;i<nPoints;i++)
        {
            Point point = points[i];
            const double offset = plane.normal[0]*point.x[0] + plane.normal[1]*point.x[1] + plane.normal[2]*point.x[2] - plane.offset;
            if (std::fabs(offset) < 0.1)
            {
                continue;
            }
            for (uint k=0;k<3;k++)
            {
                point.x[k] -= 2.0 * offset * plane.normal[k];
            }
            points.push_back(point);
        }
    }

    // Least squares with the function a0 + a1*x + a2*y + a3*z + a4*x^2/2 + a5*y^2/2 + a6*z^2/2
    // + a7*x*y + a8*x*z + a9*y*z.
    double M[10][11] = {};
    for (const Point &point : points)
    {
        const double *x = point.x;
        const double r2 = x[0]*x[0] + x[1]*x[1] + x[2]*x[2];
        const double weight = point.weight * std::exp(-0.5 * r2);
        const double basis[11] = { 1.0, x[0], x[1], x[2], 0.5*x[0]*x[0], 0.5*x[1]*x[1], 0.5*x[2]*x[2],
                                   x[0]*x[1], x[0]*x[2], x[1]*x[2], point.distance };
        for (uint i=0;i<10;i++)
        {
            for (uint j=i;j<11;j++)
            {
                M[i][j] += weight * basis[i] * basis[j];
            }
        }
    }

    // Plane fitted to the same points. It says where the interface touches walls and in which
    // direction.
    const double totalWeight = M[0][0];
    const double regularization = 1.0e-6 * totalWeight;
    double L[4][5];
    for (uint i=0;i<4;i++)
    {
        for (uint j=0;j<4;j++)
        {
            L[i][j] = M[std::min(i,j)][std::max(i,j)];
        }
        L[i][i] += regularization;
        L[i][4] = M[i][10];
    }
    double g[4];
    if (!solveSymmetric<4>(L,g))
    {
        return false;
    }
    const double steepness2 = g[1]*g[1] + g[2]*g[2] + g[3]*g[3];

    // Quadratic function without contact angles says better than the plane where the interface
    // touches walls. It is the plane if there are not enough points.
    double q[10] = { g[0], g[1], g[2], g[3], 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    if (std::any_of(planes.begin(),planes.end(),[&](const Plane &plane) { return !isPerpendicular(plane); }))
    {
        double Q[10][11];
        for (uint i=0;i<10;i++)
        {
            for (uint j=0;j<11;j++)
            {
                Q[i][j] = M[std::min(i,j)][std::max(i,j)];
            }
            Q[i][i] += 1.0e-3 * totalWeight;
        }
        double solution[10];
        if (solveSymmetric<10>(Q,solution))
        {
            std::copy(solution,solution+10,q);
        }
    }

    // Slope of the interface at the nearest point where it touches a wall is given by the
    // contact angle.
    for (const Plane &plane : planes)
    {
        if (isPerpendicular(plane))
        {
            continue;
        }
        const double *m = plane.normal;
        const double gn = g[1]*m[0] + g[2]*m[1] + g[3]*m[2];
        const double gt[3] = { g[1] - gn*m[0], g[2] - gn*m[1], g[3] - gn*m[2] };
        const double gt2 = gt[0]*gt[0] + gt[1]*gt[1] + gt[2]*gt[2];
        if (!(gt2 > 1.0e-4 * steepness2))
        {
            // The interface is parallel to the wall and does not touch it nearby.
            continue;
        }
        double x[3];
        for (uint k=0;k<3;k++)
        {
            x[k] = plane.offset * m[k] - (g[0] + gn * plane.offset) / gt2 * gt[k];
        }
        for (uint pass=0;pass<4;pass++)
        {
            // Newton's method along the wall.
            const double d[3] = { q[1] + q[4]*x[0] + q[7]*x[1] + q[8]*x[2],
                                  q[2] + q[7]*x[0] + q[5]*x[1] + q[9]*x[2],
                                  q[3] + q[8]*x[0] + q[9]*x[1] + q[6]*x[2] };
            const double distance = q[0] + 0.5 * (x[0]*(q[1]+d[0]) + x[1]*(q[2]+d[1]) + x[2]*(q[3]+d[2]));
            const double dn = d[0]*m[0] + d[1]*m[1] + d[2]*m[2];
            const double dt[3] = { d[0] - dn*m[0], d[1] - dn*m[1], d[2] - dn*m[2] };
            const double slope = std::sqrt(dt[0]*dt[0] + dt[1]*dt[1] + dt[2]*dt[2]);
            if (!(slope*slope > 0.05 * steepness2))
            {
                break;
            }
            const double move = std::clamp(-distance/slope,-0.5,0.5);
            for (uint k=0;k<3;k++)
            {
                x[k] += move * dt[k] / slope;
            }
        }
        const double r2 = x[0]*x[0] + x[1]*x[1] + x[2]*x[2];
        const double weight = contactWeight * totalWeight * std::exp(-0.5 * r2);
        // Direction along the interface which has the contact angle. The function does not
        // change in it, however thick the interface is. Thickness changes when the interface
        // moves, and small angles found from it would be wrong by several degrees.
        const double sinAngle = std::sqrt(std::max(0.0,1.0 - plane.cosAngle*plane.cosAngle));
        double d[3];
        for (uint k=0;k<3;k++)
        {
            d[k] = sinAngle * m[k] - plane.cosAngle * gt[k] / std::sqrt(gt2);
        }
        const double basis[11] = { 0.0, d[0], d[1], d[2], x[0]*d[0], x[1]*d[1], x[2]*d[2],
                                   x[0]*d[1] + x[1]*d[0], x[0]*d[2] + x[2]*d[0], x[1]*d[2] + x[2]*d[1], 0.0 };
        for (uint i=0;i<10;i++)
        {
            for (uint j=i;j<11;j++)
            {
                M[i][j] += weight * basis[i] * basis[j];
            }
        }
    }

    // Directions in which there are no points get no curvature.
    for (uint i=0;i<10;i++)
    {
        M[i][i] += regularization;
        for (uint j=0;j<i;j++)
        {
            M[i][j] = M[j][i];
        }
    }
    double a[10];
    if (!solveSymmetric<10>(M,a))
    {
        return false;
    }

    const double length = std::sqrt(a[1]*a[1] + a[2]*a[2] + a[3]*a[3]);
    if (!(length > 0.0))
    {
        return false;
    }
    const double n[3] = { a[1]/length, a[2]/length, a[3]/length };
    const double H[3][3] = { { a[4], a[7], a[8] }, { a[7], a[5], a[9] }, { a[8], a[9], a[6] } };
    // Second derivatives along the interface, S = -P*H*P/length with P = I - n*n.
    double P[3][3];
    for (uint i=0;i<3;i++)
    {
        for (uint j=0;j<3;j++)
        {
            P[i][j] = ((i == j) ? 1.0 : 0.0) - n[i]*n[j];
        }
    }
    double S[3][3] = {};
    for (uint i=0;i<3;i++)
    {
        for (uint j=0;j<3;j++)
        {
            for (uint k=0;k<3;k++)
            {
                for (uint l=0;l<3;l++)
                {
                    S[i][j] -= P[i][k] * H[k][l] * P[l][j] / length;
                }
            }
        }
    }
    double sum = 0.0;
    double sum2 = 0.0;
    for (uint i=0;i<3;i++)
    {
        sum += S[i][i];
        for (uint j=0;j<3;j++)
        {
            sum2 += S[i][j] * S[i][j];
        }
    }
    if (middle)
    {
        // Surfaces of the same height have the same curvature.
        curvature = std::clamp(sum,-2.0,2.0) / size;
        return true;
    }

    // This is the curvature of a surface through the node. The interface is at given
    // distance from it and each of its radii is longer by that distance.
    const double product = 0.5 * (sum*sum - sum2);
    const double distance = std::clamp(a[0] / length,-2.0,2.0);
    const double share = std::max(1.0 + sum * distance + product * distance * distance,0.25);
    curvature = (sum + 2.0 * product * distance) / share;

    // A smaller drop could not be seen by the mesh.
    curvature = std::clamp(curvature,-2.0,2.0) / size;
    return true;
}

double RInterfaceModel::buildAdvection(const Flow &flow)
{
    for (Edge &edge : this->edges)
    {
        edge.k12 = edge.k21 = 0.0;
    }
    const RSolverCartesianVector<RRVector> &velocity = flow.getNodeInterfaceVelocity();

    for (const Tetrahedron &t : this->tetrahedra)
    {
        double v[4][3];
        double sum[3] = { 0.0, 0.0, 0.0 };
        for (uint m=0;m<4;m++)
        {
            v[m][0] = velocity.x[t.nodes[m]];
            v[m][1] = velocity.y[t.nodes[m]];
            v[m][2] = velocity.z[t.nodes[m]];
            for (uint k=0;k<3;k++)
            {
                sum[k] += v[m][k];
            }
        }
        // Advection into node m by the gradient of node n, integrated exactly.
        auto advection = [&](uint m, uint n)
        {
            double value = 0.0;
            for (uint k=0;k<3;k++)
            {
                value -= (sum[k] + v[m][k]) * t.B[n][k];
            }
            return value * t.volume / 20.0;
        };
        for (uint e=0;e<6;e++)
        {
            uint m = edgeNodes[e][0];
            uint n = edgeNodes[e][1];
            if (t.nodes[m] > t.nodes[n])
            {
                std::swap(m,n);
            }
            Edge &edge = this->edges[t.edges[e]];
            edge.k12 += advection(m,n);
            edge.k21 += advection(n,m);
        }
    }

    std::vector<double> outflow(this->nMeshNodes,0.0);
    for (Edge &edge : this->edges)
    {
        edge.diffusion = std::max(0.0,-std::min(edge.k12,edge.k21));
        outflow[edge.n1] += edge.k12 + edge.diffusion;
        outflow[edge.n2] += edge.k21 + edge.diffusion;
    }

    double step = std::numeric_limits<double>::max();
    for (uint i=0;i<this->nMeshNodes;i++)
    {
        if (outflow[i] > 0.0)
        {
            step = std::min(step,this->nodeVolume[i] / outflow[i]);
        }
    }
    return step;
}

void RInterfaceModel::advect(double dt, const RBVector &fixedNodes, std::vector<double> &fraction) const
{
    const uint nn = this->nMeshNodes;

    std::vector<double> advection(nn,0.0);
    std::vector<double> bounded(nn,0.0);
    for (const Edge &edge : this->edges)
    {
        const double difference = fraction[edge.n2] - fraction[edge.n1];
        advection[edge.n1] += edge.k12 * difference;
        advection[edge.n2] -= edge.k21 * difference;
        bounded[edge.n1] += edge.diffusion * difference;
        bounded[edge.n2] -= edge.diffusion * difference;
    }

    // Accurate rate with the consistent mass matrix, and the bounded solution.
    std::vector<double> rate(nn,0.0);
    for (uint i=0;i<nn;i++)
    {
        const bool carried = this->nodeVolume[i] > 0.0 && !fixedNodes[i];
        bounded[i] = fraction[i] + (carried ? dt * (advection[i] + bounded[i]) / this->nodeVolume[i] : 0.0);
        rate[i] = carried ? advection[i] / this->nodeVolume[i] : 0.0;
    }
    std::vector<double> sum;
    for (uint iteration=0;iteration<nMassIterations;iteration++)
    {
        sum = advection;
        for (const Edge &edge : this->edges)
        {
            const double value = edge.mass * (rate[edge.n1] - rate[edge.n2]);
            sum[edge.n1] += value;
            sum[edge.n2] -= value;
        }
        for (uint i=0;i<nn;i++)
        {
            rate[i] = (this->nodeVolume[i] > 0.0 && !fixedNodes[i]) ? sum[i] / this->nodeVolume[i] : 0.0;
        }
    }

    // Fluxes which turn the bounded solution to the accurate one are limited so that
    // they create no new maxima and minima (Zalesak, 1979).
    std::vector<double> flux(this->edges.size());
    std::vector<double> gain(nn,0.0);
    std::vector<double> loss(nn,0.0);
    std::vector<double> upper(nn);
    std::vector<double> lower(nn);
    for (uint i=0;i<nn;i++)
    {
        upper[i] = std::max(fraction[i],bounded[i]);
        lower[i] = std::min(fraction[i],bounded[i]);
    }
    const std::vector<double> nodeUpper(upper);
    const std::vector<double> nodeLower(lower);
    for (size_t e=0;e<this->edges.size();e++)
    {
        const Edge &edge = this->edges[e];
        flux[e] = dt * (edge.mass * (rate[edge.n1] - rate[edge.n2])
                      + edge.diffusion * (fraction[edge.n1] - fraction[edge.n2]));
        gain[edge.n1] += std::max(flux[e],0.0);
        loss[edge.n1] += std::min(flux[e],0.0);
        gain[edge.n2] += std::max(-flux[e],0.0);
        loss[edge.n2] += std::min(-flux[e],0.0);
        upper[edge.n1] = std::max(upper[edge.n1],nodeUpper[edge.n2]);
        upper[edge.n2] = std::max(upper[edge.n2],nodeUpper[edge.n1]);
        lower[edge.n1] = std::min(lower[edge.n1],nodeLower[edge.n2]);
        lower[edge.n2] = std::min(lower[edge.n2],nodeLower[edge.n1]);
    }
    for (uint i=0;i<nn;i++)
    {
        // Share of gains and losses which the node can take.
        gain[i] = (gain[i] > 0.0 && !fixedNodes[i]) ? std::min(1.0,std::max(0.0,this->nodeVolume[i] * (upper[i] - bounded[i])) / gain[i]) : 1.0;
        loss[i] = (loss[i] < 0.0 && !fixedNodes[i]) ? std::min(1.0,std::max(0.0,this->nodeVolume[i] * (bounded[i] - lower[i])) / -loss[i]) : 1.0;
    }

    fraction = bounded;
    for (size_t e=0;e<this->edges.size();e++)
    {
        const uint n1 = this->edges[e].n1;
        const uint n2 = this->edges[e].n2;
        const double value = flux[e] * ((flux[e] > 0.0) ? std::min(gain[n1],loss[n2]) : std::min(loss[n1],gain[n2]));
        if (!fixedNodes[n1])
        {
            fraction[n1] += value / this->nodeVolume[n1];
        }
        if (!fixedNodes[n2])
        {
            fraction[n2] -= value / this->nodeVolume[n2];
        }
    }
    for (uint i=0;i<nn;i++)
    {
        // Rounding errors only.
        fraction[i] = std::clamp(fraction[i],0.0,1.0);
    }
}

double RInterfaceModel::findVolumeRate(const Flow &flow, const std::vector<double> &fraction) const
{
    // Integral of a divergence is the flow through boundaries.
    double firstOutflow = 0.0;
    double totalOutflow = 0.0;
    double totalVolume = 0.0;
    for (const Tetrahedron &t : this->tetrahedra)
    {
        double divergence = 0.0;
        double meanFraction = 0.0;
        double v[3] = { 0.0, 0.0, 0.0 };
        double gradient[3] = { 0.0, 0.0, 0.0 };
        for (uint m=0;m<4;m++)
        {
            const uint n = t.nodes[m];
            const double nodeVelocity[3] = { flow.nodeVelocity.x[n], flow.nodeVelocity.y[n], flow.nodeVelocity.z[n] };
            meanFraction += 0.25 * fraction[n];
            for (uint k=0;k<3;k++)
            {
                divergence += nodeVelocity[k] * t.B[m][k];
                v[k] += 0.25 * nodeVelocity[k];
                gradient[k] += fraction[n] * t.B[m][k];
            }
        }
        firstOutflow += t.volume * (v[0]*gradient[0] + v[1]*gradient[1] + v[2]*gradient[2] + meanFraction * divergence);
        totalOutflow += t.volume * divergence;
        totalVolume += t.volume;
    }
    // Inflow and outflow of a computed flow are not exactly the same. The difference
    // is shared by both fluids, otherwise it would all be added to one of them.
    return (totalVolume > 0.0) ? totalOutflow * this->findVolume(fraction) / totalVolume - firstOutflow : 0.0;
}

double RInterfaceModel::findMaxSharpeningStep() const
{
    std::vector<double> sum(this->nMeshNodes,0.0);
    for (const Tetrahedron &t : this->tetrahedra)
    {
        for (uint m=0;m<4;m++)
        {
            sum[t.nodes[m]] += this->thickness * t.size * t.volume
                             * (t.B[m][0]*t.B[m][0] + t.B[m][1]*t.B[m][1] + t.B[m][2]*t.B[m][2]);
        }
    }
    double step = std::numeric_limits<double>::max();
    for (uint i=0;i<this->nMeshNodes;i++)
    {
        if (sum[i] > 0.0)
        {
            step = std::min(step,this->nodeVolume[i] / sum[i]);
        }
    }
    return step;
}

void RInterfaceModel::sharpen(double step, const RBVector &fixedNodes, std::vector<double> &fraction) const
{
    const uint nn = this->nMeshNodes;

    // Interface normal on nodes, from the mean gradient of their elements.
    std::vector<double> normal(3*size_t(nn),0.0);
    for (const Tetrahedron &t : this->tetrahedra)
    {
        for (uint k=0;k<3;k++)
        {
            double gradient = 0.0;
            for (uint m=0;m<4;m++)
            {
                gradient += fraction[t.nodes[m]] * t.B[m][k];
            }
            for (uint n : t.nodes)
            {
                normal[3*size_t(n)+k] += t.volume * gradient;
            }
        }
    }

    // Each element moves volume between its nodes. Their sum is zero.
    std::vector<double> changes(4*this->tetrahedra.size(),0.0);
    std::vector<double> gain(nn,0.0);
    std::vector<double> loss(nn,0.0);
    for (size_t e=0;e<this->tetrahedra.size();e++)
    {
        const Tetrahedron &t = this->tetrahedra[e];
        double n[3] = { 0.0, 0.0, 0.0 };
        double gradient[3] = { 0.0, 0.0, 0.0 };
        double compression = 0.0;
        for (uint m=0;m<4;m++)
        {
            const double f = fraction[t.nodes[m]];
            compression += 0.25 * f * (1.0 - f);
            for (uint k=0;k<3;k++)
            {
                n[k] += normal[3*size_t(t.nodes[m])+k];
                gradient[k] += f * t.B[m][k];
            }
        }
        const double length = std::sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
        if (!(length > 0.0))
        {
            continue;
        }
        const double slope = (gradient[0]*n[0] + gradient[1]*n[1] + gradient[2]*n[2]) / length;
        const double flux = step * t.volume * (compression - this->thickness * t.size * slope) / length;
        for (uint m=0;m<4;m++)
        {
            const double change = flux * (t.B[m][0]*n[0] + t.B[m][1]*n[1] + t.B[m][2]*n[2]);
            changes[4*e+m] = change;
            gain[t.nodes[m]] += std::max(change,0.0);
            loss[t.nodes[m]] += std::min(change,0.0);
        }
    }

    for (uint i=0;i<nn;i++)
    {
        gain[i] = (gain[i] > 0.0 && !fixedNodes[i]) ? std::min(1.0,this->nodeVolume[i] * (1.0 - fraction[i]) / gain[i]) : 1.0;
        loss[i] = (loss[i] < 0.0 && !fixedNodes[i]) ? std::min(1.0,this->nodeVolume[i] * fraction[i] / -loss[i]) : 1.0;
    }
    for (size_t e=0;e<this->tetrahedra.size();e++)
    {
        const Tetrahedron &t = this->tetrahedra[e];
        double share = 1.0;
        for (uint m=0;m<4;m++)
        {
            share = std::min(share,(changes[4*e+m] > 0.0) ? gain[t.nodes[m]] : loss[t.nodes[m]]);
        }
        for (uint m=0;m<4;m++)
        {
            if (!fixedNodes[t.nodes[m]])
            {
                fraction[t.nodes[m]] += share * changes[4*e+m] / this->nodeVolume[t.nodes[m]];
            }
        }
    }
    for (uint i=0;i<nn;i++)
    {
        // Rounding errors only.
        fraction[i] = std::clamp(fraction[i],0.0,1.0);
    }
}

void RInterfaceModel::correctVolume(double volume, const RBVector &fixedNodes, std::vector<double> &fraction) const
{
    for (uint iteration=0;iteration<maxVolumeIterations;iteration++)
    {
        const double difference = volume - this->findVolume(fraction);
        double interfaceVolume = 0.0;
        for (uint i=0;i<this->nMeshNodes;i++)
        {
            if (!fixedNodes[i])
            {
                interfaceVolume += this->nodeVolume[i] * fraction[i] * (1.0 - fraction[i]);
            }
        }
        if (std::fabs(difference) <= 1.0e-14 * volume || !(interfaceVolume > 0.0))
        {
            return;
        }
        // Values can not leave the interval from 0 to 1 when the share is below 1.
        const double share = std::clamp(difference / interfaceVolume,-0.5,0.5);
        for (uint i=0;i<this->nMeshNodes;i++)
        {
            if (!fixedNodes[i])
            {
                fraction[i] += share * fraction[i] * (1.0 - fraction[i]);
            }
        }
    }
}

double RInterfaceModel::findVolume(const std::vector<double> &fraction) const
{
    return std::inner_product(fraction.begin(),fraction.end(),this->nodeVolume.begin(),0.0);
}
