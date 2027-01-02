#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "rinterfacemodel.h"

//! Share of the longest time step for which upwinded advection is bounded.
static const double courantNumber = 0.5;
//! Iterations of the consistent mass matrix.
static const uint nMassIterations = 3;
//! Share of the longest stable step of sharpening.
static const double sharpeningSafety = 0.5;
static const uint maxVolumeIterations = 20;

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

    this->meshReady = true;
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
