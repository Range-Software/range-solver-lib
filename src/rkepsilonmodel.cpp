#include <algorithm>
#include <cmath>

#include "rkepsilonmodel.h"
#include "rsolverfluid.h"

//! Constants of the standard k-epsilon model (Launder and Spalding, 1974).
static const double cMu = 0.09;
static const double c1 = 1.44;
static const double c2 = 1.92;
static const double sigmaEpsilon = 1.3;
//! Constant of the law of the wall.
static const double kappa = 0.41;
//! Size of eddies at inflow relative to the hydraulic diameter.
static const double inflowLengthRatio = 0.07;
//! Size of eddies far from walls relative to the largest wall distance, used
//! only for initial values.
static const double initialLengthRatio = 0.14;
//! The lowest turbulence intensity of initial values. The equations can not
//! create turbulence from nothing.
static const double minInitialIntensity = 0.05;
//! Production is limited to this multiple of dissipation.
static const double productionLimit = 10.0;
//! Upper end of the viscous sublayer.
static const double sublayerYPlus = 11.0;
//! Share by which values move to the solution in one pass.
static const double relaxation = 0.7;
//! The lowest values relative to the stream velocity.
static const double minEnergyRatio = 1.0e-10;
static const double minDissipationRatio = 1.0e-12;
//! Accuracy and the largest number of Gauss-Seidel iterations.
static const double solverAccuracy = 1.0e-9;
static const uint maxSolverIterations = 2000;

//! Dissipation rate of turbulence with eddies of given size.
static double findDissipation(double energy, double length)
{
    return std::pow(cMu,0.75) * std::pow(energy,1.5) / length;
}

static bool isFluidElement(const RKEpsilonModel::Flow &flow, uint elementID)
{
    return flow.computableElements[elementID] &&
           R_ELEMENT_TYPE_IS_VOLUME(flow.rModel.getElement(elementID).getType());
}

static double findSpeed(const RKEpsilonModel::Flow &flow, uint nodeID)
{
    return RR3Vector(flow.nodeVelocity.x[nodeID],
                     flow.nodeVelocity.y[nodeID],
                     flow.nodeVelocity.z[nodeID]).length();
}

void RKEpsilonModel::TransportSystem::buildPattern(const Flow &flow)
{
    const uint nn = flow.rModel.getNNodes();

    std::vector<std::vector<uint>> neighbors(nn);
    for (uint i=0;i<flow.rModel.getNElements();i++)
    {
        if (!isFluidElement(flow,i))
        {
            continue;
        }
        const RElement &rElement = flow.rModel.getElement(i);
        for (uint m=0;m<rElement.size();m++)
        {
            for (uint n=0;n<rElement.size();n++)
            {
                if (m != n)
                {
                    neighbors[rElement.getNodeId(m)].push_back(rElement.getNodeId(n));
                }
            }
        }
    }

    this->rowStarts.assign(nn+1,0);
    this->columns.clear();
    for (uint i=0;i<nn;i++)
    {
        std::vector<uint> &row = neighbors[i];
        std::sort(row.begin(),row.end());
        row.erase(std::unique(row.begin(),row.end()),row.end());
        this->columns.insert(this->columns.end(),row.begin(),row.end());
        this->rowStarts[i+1] = this->columns.size();
        std::vector<uint>().swap(row);
    }
    this->clear();
}

bool RKEpsilonModel::TransportSystem::hasPattern(uint nNodes) const
{
    return (this->rowStarts.size() == size_t(nNodes) + 1);
}

void RKEpsilonModel::TransportSystem::clear()
{
    const size_t nn = this->rowStarts.empty() ? 0 : this->rowStarts.size() - 1;
    this->values.assign(this->columns.size(),0.0);
    this->diagonal.assign(nn,0.0);
    this->rhs.assign(nn,0.0);
}

void RKEpsilonModel::TransportSystem::add(const RElement &rElement, std::vector<double> &Ae, const std::vector<double> &be)
{
    const uint nen = rElement.size();

    for (uint m=0;m<nen;m++)
    {
        for (uint n=m+1;n<nen;n++)
        {
            const double d = std::max(0.0,std::max(Ae[m*nen+n],Ae[n*nen+m]));
            Ae[m*nen+n] -= d;
            Ae[n*nen+m] -= d;
            Ae[m*nen+m] += d;
            Ae[n*nen+n] += d;
        }
    }

    for (uint m=0;m<nen;m++)
    {
        const uint row = rElement.getNodeId(m);
        this->diagonal[row] += Ae[m*nen+m];
        this->rhs[row] += be[m];
        const auto first = this->columns.begin() + std::ptrdiff_t(this->rowStarts[row]);
        const auto last = this->columns.begin() + std::ptrdiff_t(this->rowStarts[row+1]);
        for (uint n=0;n<nen;n++)
        {
            if (m != n)
            {
                this->values[size_t(std::lower_bound(first,last,rElement.getNodeId(n)) - this->columns.begin())] += Ae[m*nen+n];
            }
        }
    }
}

void RKEpsilonModel::TransportSystem::solve(const RBVector &fixedNodes, RRVector &x) const
{
    const uint nn = uint(this->diagonal.size());

    for (uint iteration=0;iteration<maxSolverIterations;iteration++)
    {
        double changeNorm2 = 0.0;
        double norm2 = 0.0;
        for (uint i=0;i<nn;i++)
        {
            const uint row = (iteration % 2 == 0) ? i : nn - 1 - i;
            if (fixedNodes[row] || !(this->diagonal[row] > 0.0))
            {
                continue;
            }
            double value = this->rhs[row];
            for (size_t j=this->rowStarts[row];j<this->rowStarts[row+1];j++)
            {
                value -= this->values[j] * x[this->columns[j]];
            }
            value /= this->diagonal[row];
            changeNorm2 += (value - x[row]) * (value - x[row]);
            norm2 += value * value;
            x[row] = value;
        }
        if (changeNorm2 <= solverAccuracy * solverAccuracy * norm2)
        {
            break;
        }
    }
}

RKEpsilonModel::RKEpsilonModel()
    : energyConvergence(1.0)
    , dissipationConvergence(1.0)
{

}

bool RKEpsilonModel::isEmpty() const
{
    for (uint i=0;i<this->nodeEnergy.size();i++)
    {
        if (this->nodeEnergy[i] > 0.0 && this->nodeDissipation[i] > 0.0)
        {
            return false;
        }
    }
    return true;
}

void RKEpsilonModel::meshChanged()
{
    this->energySystem = TransportSystem();
    this->dissipationSystem = TransportSystem();
}

void RKEpsilonModel::initialize(const Flow &flow, double turbulenceIntensity)
{
    const uint nn = flow.rModel.getNNodes();
    const double maxWallDistance = RKEpsilonModel::findMaxWallDistance(flow.nodeWallDistance);
    const double fluctuation = std::max(turbulenceIntensity,minInitialIntensity) * flow.streamVelocity;
    const double energy = 1.5 * fluctuation * fluctuation;

    this->nodeEnergy.resize(nn);
    this->nodeEnergy.fill(0.0);
    this->nodeDissipation.resize(nn);
    this->nodeDissipation.fill(0.0);

    for (uint i=0;i<flow.rModel.getNElements();i++)
    {
        if (!isFluidElement(flow,i))
        {
            continue;
        }
        const RElement &rElement = flow.rModel.getElement(i);
        for (uint j=0;j<rElement.size();j++)
        {
            const uint nodeID = rElement.getNodeId(j);
            const double length = std::min(kappa * flow.nodeWallDistance[nodeID],initialLengthRatio * maxWallDistance);
            this->nodeEnergy[nodeID] = energy;
            this->nodeDissipation[nodeID] = findDissipation(energy,std::max(length,1.0e-3 * maxWallDistance));
        }
    }

    this->energyConvergence = 1.0;
    this->dissipationConvergence = 1.0;
}

void RKEpsilonModel::startTimeStep()
{
    this->nodeEnergyOld = this->nodeEnergy;
    this->nodeDissipationOld = this->nodeDissipation;
}

void RKEpsilonModel::solve(const Flow &flow, double turbulenceIntensity)
{
    const uint nn = flow.rModel.getNNodes();
    const uint ne = flow.rModel.getNElements();
    const RTimeSolver &rTimeSolver = flow.rModel.getTimeSolver();
    const bool unsteady = rTimeSolver.getEnabled();
    const double dt = rTimeSolver.getCurrentTimeStepSize();
    const double maxWallDistance = RKEpsilonModel::findMaxWallDistance(flow.nodeWallDistance);
    const double v2 = flow.streamVelocity * flow.streamVelocity;
    const double minEnergy = std::max(minEnergyRatio * v2,RConstants::eps * RConstants::eps);
    const double minDissipation = std::max(minDissipationRatio * v2 * flow.streamVelocity / maxWallDistance,RConstants::eps * RConstants::eps);

    if (!this->energySystem.hasPattern(nn))
    {
        this->energySystem.buildPattern(flow);
        this->dissipationSystem = this->energySystem;
    }
    this->energySystem.clear();
    this->dissipationSystem.clear();

    // Kinematic viscosity on nodes off the wall in elements touching it. Their
    // dissipation rate is prescribed by the wall treatment.
    std::vector<double> wallViscosity(nn,0.0);

    std::vector<double> Ke;
    std::vector<double> De;
    std::vector<double> ke;
    std::vector<double> de;

    for (uint i=0;i<ne;i++)
    {
        if (!isFluidElement(flow,i))
        {
            continue;
        }
        const RElement &rElement = flow.rModel.getElement(i);
        const uint nen = rElement.size();
        const double ro = flow.elementDensity[i];
        const double u = flow.elementViscosity[i];
        const double ut = flow.elementTurbulentViscosity[i];

        // Element means
        uint nOff = 0;
        double energy = 0.0;
        double dissipation = 0.0;
        double wallSpeed = 0.0;
        double wallDistance = 0.0;
        RR3Vector velocity(0.0,0.0,0.0);
        for (uint n=0;n<nen;n++)
        {
            const uint nodeID = rElement.getNodeId(n);
            energy += this->nodeEnergy[nodeID] / double(nen);
            dissipation += this->nodeDissipation[nodeID] / double(nen);
            velocity[0] += flow.nodeVelocity.x[nodeID] / double(nen);
            velocity[1] += flow.nodeVelocity.y[nodeID] / double(nen);
            velocity[2] += flow.nodeVelocity.z[nodeID] / double(nen);
            if (!flow.wallNodes[nodeID])
            {
                wallSpeed += findSpeed(flow,nodeID);
                wallDistance += flow.nodeWallDistance[nodeID];
                nOff++;
            }
        }
        energy = std::max(energy,minEnergy);
        dissipation = std::max(dissipation,minDissipation);
        const bool atWall = (nOff < nen);

        Ke.assign(nen*nen,0.0);
        De.assign(nen*nen,0.0);
        ke.assign(nen,0.0);
        de.assign(nen,0.0);

        // Production, and dissipation divided by turbulent kinetic energy
        double wallShearRate2 = 0.0;
        double wallReaction = 0.0;
        if (atWall && nOff > 0)
        {
            wallSpeed /= double(nOff);
            wallDistance /= double(nOff);

            double uPlus = 0.0;
            double yPlus = 0.0;
            RSolverFluid::findWallLaw(ro * wallSpeed * wallDistance / u,uPlus,yPlus);

            // Mean over the layer under the law of the wall. In the viscous
            // sublayer turbulence is damped by viscosity.
            wallShearRate2 = (wallSpeed / wallDistance) * (wallSpeed / wallDistance);
            wallReaction = ro * std::pow(cMu,0.75) * std::sqrt(energy) * uPlus / wallDistance;
            if (yPlus < sublayerYPlus)
            {
                wallReaction = std::max(wallReaction,2.0 * u / (wallDistance * wallDistance));
            }

            for (uint n=0;n<nen;n++)
            {
                const uint nodeID = rElement.getNodeId(n);
                if (!flow.wallNodes[nodeID])
                {
                    wallViscosity[nodeID] = std::max(wallViscosity[nodeID],u / ro);
                }
            }
        }

        const uint nInp = RElement::getNIntegrationPoints(rElement.getType());
        for (uint intPoint=0;intPoint<nInp;intPoint++)
        {
            const RElementShapeFunction &rShapeFunction = RElement::getShapeFunction(rElement.getType(),intPoint);
            const RRVector &N = rShapeFunction.getN();
            const RRMatrix &B = flow.shapeDerivations[i]->getDerivative(intPoint);
            const double integValue = flow.shapeDerivations[i]->getJacobian(intPoint) * rShapeFunction.getW();

            double shearRate2 = wallShearRate2;
            if (!atWall)
            {
                double gradient[3][3] = {{0.0,0.0,0.0},{0.0,0.0,0.0},{0.0,0.0,0.0}};
                for (uint n=0;n<nen;n++)
                {
                    const uint nodeID = rElement.getNodeId(n);
                    for (uint k=0;k<3;k++)
                    {
                        gradient[0][k] += flow.nodeVelocity.x[nodeID] * B[n][k];
                        gradient[1][k] += flow.nodeVelocity.y[nodeID] * B[n][k];
                        gradient[2][k] += flow.nodeVelocity.z[nodeID] * B[n][k];
                    }
                }
                for (uint j=0;j<3;j++)
                {
                    for (uint k=0;k<3;k++)
                    {
                        const double s = 0.5 * (gradient[j][k] + gradient[k][j]);
                        shearRate2 += 2.0 * s * s;
                    }
                }
            }
            const double reaction = atWall ? wallReaction : ro * dissipation / energy;
            const double production = std::min(ut * shearRate2,productionLimit * reaction * energy);

            for (uint m=0;m<nen;m++)
            {
                const uint nodeID = rElement.getNodeId(m);
                const double weight = N[m] * integValue;
                for (uint n=0;n<nen;n++)
                {
                    const double convection = weight * ro * (velocity[0]*B[n][0] + velocity[1]*B[n][1] + velocity[2]*B[n][2]);
                    const double diffusion = integValue * (B[m][0]*B[n][0] + B[m][1]*B[n][1] + B[m][2]*B[n][2]);
                    Ke[m*nen+n] += convection + (u + ut) * diffusion;
                    De[m*nen+n] += convection + (u + ut / sigmaEpsilon) * diffusion;
                }
                // Sources are lumped. Losses go to the diagonal.
                Ke[m*nen+m] += weight * reaction;
                De[m*nen+m] += weight * c2 * reaction;
                ke[m] += weight * production;
                de[m] += weight * c1 * production * dissipation / energy;
                if (unsteady)
                {
                    Ke[m*nen+m] += weight * ro / dt;
                    De[m*nen+m] += weight * ro / dt;
                    ke[m] += weight * ro / dt * this->nodeEnergyOld[nodeID];
                    de[m] += weight * ro / dt * this->nodeDissipationOld[nodeID];
                }
            }
        }

        this->energySystem.add(rElement,Ke,ke);
        if (!atWall)
        {
            this->dissipationSystem.add(rElement,De,de);
        }
    }

    RBVector fixedNodes(nn,false);
    RRVector energy(this->nodeEnergy);
    RRVector dissipation(this->nodeDissipation);

    this->applyInflow(flow,turbulenceIntensity,fixedNodes,energy,dissipation);

    this->energySystem.solve(fixedNodes,energy);
    this->energyConvergence = RKEpsilonModel::relax(energy,minEnergy,this->nodeEnergy);

    for (uint i=0;i<nn;i++)
    {
        if (!fixedNodes[i] && wallViscosity[i] > 0.0)
        {
            const double y = flow.nodeWallDistance[i];
            const double k = std::max(this->nodeEnergy[i],minEnergy);
            // The larger of the logarithmic layer and viscous sublayer values
            dissipation[i] = std::max(findDissipation(k,kappa * y),2.0 * wallViscosity[i] * k / (y * y));
            fixedNodes[i] = true;
        }
    }
    this->dissipationSystem.solve(fixedNodes,dissipation);
    this->dissipationConvergence = RKEpsilonModel::relax(dissipation,minDissipation,this->nodeDissipation);
}

double RKEpsilonModel::findTurbulentViscosity(const RElement &rElement, double density, double maxWallDistance) const
{
    const uint nen = rElement.size();
    double energy = 0.0;
    double dissipation = 0.0;
    for (uint i=0;i<nen;i++)
    {
        energy += this->nodeEnergy[rElement.getNodeId(i)] / double(nen);
        dissipation += this->nodeDissipation[rElement.getNodeId(i)] / double(nen);
    }
    if (!(energy > 0.0))
    {
        return 0.0;
    }
    // Eddies are never larger than the space between walls.
    const double maxViscosity = std::pow(cMu,0.25) * std::sqrt(energy) * kappa * maxWallDistance;
    if (cMu * energy * energy >= maxViscosity * dissipation)
    {
        return density * maxViscosity;
    }
    return density * cMu * energy * energy / dissipation;
}

double RKEpsilonModel::findMaxWallDistance(const RRVector &nodeWallDistance)
{
    double maxWallDistance = RConstants::eps;
    for (uint i=0;i<nodeWallDistance.size();i++)
    {
        maxWallDistance = std::max(maxWallDistance,nodeWallDistance[i]);
    }
    return maxWallDistance;
}

void RKEpsilonModel::applyInflow(const Flow &flow, double turbulenceIntensity, RBVector &inflowNodes, RRVector &energy, RRVector &dissipation) const
{
    for (uint i=0;i<flow.rModel.getNSurfaces();i++)
    {
        const RSurface &rSurface = flow.rModel.getSurface(i);
        if (!rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_INFLOW_VELOCITY) &&
            !rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_INFLOW_VOLURATE))
        {
            continue;
        }

        // The middle of an opening is half of its hydraulic diameter away from
        // walls, also when it is cut by a symmetry plane.
        double maxWallDistance = 0.0;
        for (uint j=0;j<rSurface.size();j++)
        {
            const RElement &rElement = flow.rModel.getElement(rSurface.get(j));
            for (uint k=0;k<rElement.size();k++)
            {
                maxWallDistance = std::max(maxWallDistance,flow.nodeWallDistance[rElement.getNodeId(k)]);
            }
        }
        if (!(maxWallDistance > 0.0))
        {
            continue;
        }
        const double length = inflowLengthRatio * 2.0 * maxWallDistance;

        for (uint j=0;j<rSurface.size();j++)
        {
            const RElement &rElement = flow.rModel.getElement(rSurface.get(j));
            for (uint k=0;k<rElement.size();k++)
            {
                const uint nodeID = rElement.getNodeId(k);
                if (!flow.wallNodes[nodeID])
                {
                    const double fluctuation = turbulenceIntensity * findSpeed(flow,nodeID);
                    energy[nodeID] = 1.5 * fluctuation * fluctuation;
                    dissipation[nodeID] = findDissipation(energy[nodeID],length);
                    inflowNodes[nodeID] = true;
                }
            }
        }
    }
}

double RKEpsilonModel::relax(const RRVector &solution, double minValue, RRVector &values)
{
    double changeNorm2 = 0.0;
    double norm2 = 0.0;
    for (uint i=0;i<values.size();i++)
    {
        // Nodes out of the fluid have no turbulence.
        if (!(solution[i] > 0.0) && !(values[i] > 0.0))
        {
            continue;
        }
        const double change = relaxation * (std::max(solution[i],minValue) - values[i]);
        values[i] += change;
        changeNorm2 += change * change;
        norm2 += values[i] * values[i];
    }
    return (norm2 > 0.0) ? std::sqrt(changeNorm2 / norm2) : 0.0;
}
