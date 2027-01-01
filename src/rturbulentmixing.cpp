#include <algorithm>
#include <cmath>

#include "rsolverfluid.h"
#include "rturbulentmixing.h"

const double RTurbulentMixing::prandtlNumber = 0.85;
const double RTurbulentMixing::schmidtNumber = 0.7;

//! Share of the wall distance which nodes of the wall represent.
static const double nodeDistanceShare = 0.36787944117144233;
//! It is reached outside of the buffer layer.
static const double bufferLayerYPlus = 11.0;
static const double minNodeDistanceShare = 1.0e-6;
//! Contaminants may have no molecular diffusion.
static const double maxPrandtlNumber = 1.0e6;

bool RTurbulentMixing::isAvailable(const RModel &rModel)
{
    const uint viscosityPosition = rModel.findVariable(R_VARIABLE_TURBULENT_VISCOSITY);
    const uint yPlusPosition = rModel.findVariable(R_VARIABLE_Y_PLUS);
    if (viscosityPosition == RConstants::eod || yPlusPosition == RConstants::eod)
    {
        return false;
    }
    const RVariable &viscosity = rModel.getVariable(viscosityPosition);
    const RVariable &yPlus = rModel.getVariable(yPlusPosition);
    return (viscosity.getApplyType() == R_VARIABLE_APPLY_ELEMENT &&
            viscosity.getValues(0).size() == rModel.getNElements() &&
            yPlus.getApplyType() == R_VARIABLE_APPLY_NODE &&
            yPlus.getValues(0).size() == rModel.getNNodes());
}

double RTurbulentMixing::findWallLaw(double yPlus, double prandtlNumber)
{
    if (!(yPlus > 0.0) || !(prandtlNumber > 0.0))
    {
        return 0.0;
    }

    const double conductive = prandtlNumber * yPlus;
    const double beta = std::pow(3.85 * std::cbrt(prandtlNumber) - 1.3,2) + 2.12 * std::log(prandtlNumber);
    const double gamma = 0.01 * std::pow(conductive,4) / (1.0 + 5.0 * std::pow(prandtlNumber,3) * yPlus);

    double value = conductive * std::exp(-gamma);
    if (gamma > 0.0)
    {
        value += (2.12 * std::log(1.0 + yPlus) + beta) * std::exp(-1.0/gamma);
    }
    // Eddies can only lower the resistance of a layer of still fluid.
    return std::min(value,conductive);
}

RTurbulentMixing::WallConductivity RTurbulentMixing::findWallConductivity(double yPlus, double prandtlNumber, double conductivity)
{
    WallConductivity wallConductivity = { conductivity, conductivity / minNodeDistanceShare, conductivity };
    if (!(yPlus > 0.0) || !(prandtlNumber > 0.0))
    {
        return wallConductivity;
    }

    // Resistance of the layer is y/total = T+/(ro*c*uTau), so total = k*Pr*y+/T+. Resistances of
    // both parts add up to it.
    const double share = std::max(nodeDistanceShare * (1.0 - std::exp(-std::pow(yPlus/bufferLayerYPlus,2))),minNodeDistanceShare);
    const double totalLaw = RTurbulentMixing::findWallLaw(yPlus,prandtlNumber);
    const double surfaceLaw = RTurbulentMixing::findWallLaw(share*yPlus,prandtlNumber);
    const double scale = conductivity * prandtlNumber * yPlus;

    wallConductivity.total = scale / totalLaw;
    wallConductivity.surface = scale / surfaceLaw;
    wallConductivity.element = (totalLaw > surfaceLaw) ? scale / (totalLaw - surfaceLaw) : wallConductivity.total;
    return wallConductivity;
}

void RTurbulentMixing::addToConductivity(const RModel &rModel,
                                         const RBVector &elements,
                                         const RRVector &elementViscosity,
                                         const RRVector &elementCapacity,
                                         double turbulentPrandtlNumber,
                                         RRVector &elementConductivity)
{
    this->totalConductivity.clear();
    this->surfaceConductivity.clear();
    this->lawNodes.clear();

    if (!RTurbulentMixing::isAvailable(rModel))
    {
        return;
    }

    const RRVector turbulentViscosity = rModel.getVariable(rModel.findVariable(R_VARIABLE_TURBULENT_VISCOSITY)).getValues(0);
    const RRVector nodeYPlus = rModel.getVariable(rModel.findVariable(R_VARIABLE_Y_PLUS)).getValues(0);

    // It is stored only on nodes of walls, along which the fluid moves.
    this->lawNodes.resize(rModel.getNNodes());
    for (uint i=0;i<rModel.getNNodes();i++)
    {
        this->lawNodes[i] = (nodeYPlus[i] > 0.0);
    }
    this->totalConductivity = elementConductivity;
    this->surfaceConductivity = elementConductivity;
    this->surfaceConductivity *= 1.0 / minNodeDistanceShare;

    #pragma omp parallel for default(shared)
    for (int64_t i=0;i<int64_t(rModel.getNElements());i++)
    {
        const uint elementID = uint(i);
        const RElement &rElement = rModel.getElement(elementID);
        if (!elements[elementID] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()) || !(turbulentViscosity[elementID] > 0.0))
        {
            continue;
        }

        bool atWall = false;
        for (uint j=0;j<rElement.size() && !atWall;j++)
        {
            atWall = this->lawNodes[rElement.getNodeId(j)];
        }

        if (!atWall)
        {
            elementConductivity[elementID] += elementCapacity[elementID] * turbulentViscosity[elementID] / turbulentPrandtlNumber;
            this->totalConductivity[elementID] = elementConductivity[elementID];
            continue;
        }

        // Turbulent viscosity at a wall is not a property of the flow, it makes up for
        // the velocity profile which the element can not follow. Profile of temperature
        // is different, so only the wall distance is taken from it.
        const double viscosity = elementViscosity[elementID];
        const double minConductivity = viscosity * elementCapacity[elementID] / maxPrandtlNumber;
        if (minConductivity > 0.0)
        {
            const double conductivity = std::max(elementConductivity[elementID],minConductivity);
            const double yPlus = RSolverFluid::findYPlus(1.0 + turbulentViscosity[elementID] / viscosity);
            const WallConductivity wallConductivity = RTurbulentMixing::findWallConductivity(yPlus,viscosity * elementCapacity[elementID] / conductivity,conductivity);
            this->totalConductivity[elementID] = wallConductivity.total;
            this->surfaceConductivity[elementID] = wallConductivity.surface;
            elementConductivity[elementID] = wallConductivity.element;
        }
    }
}

void RTurbulentMixing::releaseWalls(const RModel &rModel,
                                    RProblemType problemType,
                                    const RBVector &elements,
                                    const std::vector<RElementShapeDerivation *> &shapeDerivations,
                                    const RBVector &sourceNodes,
                                    RBook &nodeBook,
                                    RRVector &nodeValues)
{
    this->clearWalls();

    const uint nn = rModel.getNNodes();
    const uint ne = rModel.getNElements();
    if (this->lawNodes.size() != nn || this->totalConductivity.size() != ne)
    {
        return;
    }

    std::vector<std::vector<uint>> nodeToVolumeElements(nn);
    for (uint i=0;i<ne;i++)
    {
        const RElement &rElement = rModel.getElement(i);
        if (elements[i] && R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            for (uint j=0;j<rElement.size();j++)
            {
                nodeToVolumeElements[rElement.getNodeId(j)].push_back(i);
            }
        }
    }

    auto isHeld = [&nodeBook](uint nodeID)
    {
        uint position = 0;
        return !nodeBook.getValue(nodeID,position);
    };

    // Conditions of the flow are not in the model if only heat or contaminants are
    // computed. Most faces of a wall have y+ on all nodes, other surfaces only some in
    // corners. Nodes in corners of a wall may have none, as no fluid moves next to them.
    RBVector surfaceIsWall(rModel.getNSurfaces(),false);
    RBVector nodeIsOnWall(this->lawNodes);
    for (uint i=0;i<rModel.getNSurfaces();i++)
    {
        const RSurface &rSurface = rModel.getSurface(i);
        uint nLawFaces = 0;
        for (uint j=0;j<rSurface.size();j++)
        {
            const RElement &rElement = rModel.getElement(rSurface.get(j));
            bool lawFace = true;
            for (uint k=0;k<rElement.size() && lawFace;k++)
            {
                lawFace = this->lawNodes[rElement.getNodeId(k)];
            }
            nLawFaces += lawFace ? 1 : 0;
        }
        surfaceIsWall[i] = (2*nLawFaces > rSurface.size());
        for (uint j=0;j<rSurface.size() && surfaceIsWall[i];j++)
        {
            const RElement &rElement = rModel.getElement(rSurface.get(j));
            for (uint k=0;k<rElement.size();k++)
            {
                nodeIsOnWall[rElement.getNodeId(k)] = true;
            }
        }
    }

    // Transfer coefficients. Where all nodes of the volume element are on walls, in corners,
    // there is no flow to find them from, and they are taken from neighbours.
    std::vector<uint> walls;
    std::vector<uint> corners;
    RBVector heldNodes(nn,false);
    RBVector lawFaceNodes(nn,false);
    this->wallFaces.resize(ne,false);
    this->surfaceCoefficient.resize(ne,0.0);
    this->totalCoefficient.resize(ne,0.0);

    for (uint i=0;i<rModel.getNSurfaces();i++)
    {
        const RSurface &rSurface = rModel.getSurface(i);
        bool prescribed = false;
        for (uint j=0;j<rSurface.getNBoundaryConditions();j++)
        {
            const RBoundaryCondition &rBoundaryCondition = rSurface.getBoundaryCondition(j);
            prescribed = prescribed || (rBoundaryCondition.getExplicit() &&
                                        (RBoundaryCondition::getProblemTypeMask(rBoundaryCondition.getType()) & problemType));
        }

        for (uint j=0;j<rSurface.size();j++)
        {
            const uint elementID = rSurface.get(j);
            const RElement &rElement = rModel.getElement(elementID);

            bool lawFace = surfaceIsWall[i] && rElement.size() > 0;
            bool released = lawFace;
            for (uint k=0;k<rElement.size() && released;k++)
            {
                released = isHeld(rElement.getNodeId(k));
            }

            // Fluid can be on both sides
            uint nVolumeElements = 0;
            uint nCornerElements = 0;
            if (lawFace)
            {
                for (uint volumeElementID : nodeToVolumeElements[rElement.getNodeId(0)])
                {
                    const RElement &rVolumeElement = rModel.getElement(volumeElementID);
                    bool hasFace = true;
                    for (uint k=1;k<rElement.size() && hasFace;k++)
                    {
                        hasFace = rVolumeElement.hasNodeId(rElement.getNodeId(k));
                    }
                    if (!hasFace)
                    {
                        continue;
                    }
                    nVolumeElements++;
                    bool corner = true;
                    for (uint k=0;k<rVolumeElement.size() && corner;k++)
                    {
                        corner = nodeIsOnWall[rVolumeElement.getNodeId(k)];
                    }
                    if (corner || !shapeDerivations[volumeElementID])
                    {
                        nCornerElements++;
                        continue;
                    }
                    const double gradient = RTurbulentMixing::findWallGradient(rModel,elementID,volumeElementID,*shapeDerivations[volumeElementID]);
                    this->surfaceCoefficient[elementID] += this->surfaceConductivity[volumeElementID] * gradient;
                    this->totalCoefficient[elementID] += this->totalConductivity[volumeElementID] * gradient;
                }
                lawFace = (nVolumeElements > 0);
            }

            this->wallFaces[elementID] = lawFace && released;
            if (lawFace)
            {
                (nCornerElements > 0 ? corners : walls).push_back(elementID);
                for (uint k=0;k<rElement.size();k++)
                {
                    lawFaceNodes[rElement.getNodeId(k)] = true;
                }
            }
            if (prescribed && !this->wallFaces[elementID])
            {
                // Inflow keeps its value up to the edge of the wall.
                for (uint k=0;k<rElement.size();k++)
                {
                    heldNodes[rElement.getNodeId(k)] = true;
                }
            }
        }
    }

    if (walls.empty())
    {
        this->clearWalls();
        return;
    }

    // Spread coefficients to corners, which can be several faces wide.
    RRVector nodeSurfaceCoefficient(nn,0.0);
    RRVector nodeTotalCoefficient(nn,0.0);
    std::vector<uint> nodeCount(nn,0);
    auto addToNodes = [&](uint elementID)
    {
        const RElement &rElement = rModel.getElement(elementID);
        for (uint k=0;k<rElement.size();k++)
        {
            nodeSurfaceCoefficient[rElement.getNodeId(k)] += this->surfaceCoefficient[elementID];
            nodeTotalCoefficient[rElement.getNodeId(k)] += this->totalCoefficient[elementID];
            nodeCount[rElement.getNodeId(k)]++;
        }
    };
    for (uint elementID : walls)
    {
        addToNodes(elementID);
    }
    while (!corners.empty())
    {
        std::vector<uint> found;
        std::vector<uint> remaining;
        for (uint elementID : corners)
        {
            const RElement &rElement = rModel.getElement(elementID);
            uint count = 0;
            double surface = 0.0;
            double total = 0.0;
            for (uint k=0;k<rElement.size();k++)
            {
                surface += nodeSurfaceCoefficient[rElement.getNodeId(k)];
                total += nodeTotalCoefficient[rElement.getNodeId(k)];
                count += nodeCount[rElement.getNodeId(k)];
            }
            if (count == 0)
            {
                remaining.push_back(elementID);
                continue;
            }
            this->surfaceCoefficient[elementID] = surface / double(count);
            this->totalCoefficient[elementID] = total / double(count);
            found.push_back(elementID);
        }
        if (found.empty())
        {
            // Not connected to any wall with flow
            for (uint elementID : remaining)
            {
                this->surfaceCoefficient[elementID] = 0.0;
                this->totalCoefficient[elementID] = 0.0;
                this->wallFaces[elementID] = false;
            }
            break;
        }
        for (uint elementID : found)
        {
            addToNodes(elementID);
            walls.push_back(elementID);
        }
        corners = remaining;
    }

    this->wallNodes.resize(nn,false);
    for (uint elementID : walls)
    {
        if (!this->wallFaces[elementID])
        {
            continue;
        }
        const RElement &rElement = rModel.getElement(elementID);
        for (uint k=0;k<rElement.size();k++)
        {
            this->wallNodes[rElement.getNodeId(k)] = !heldNodes[rElement.getNodeId(k)];
        }
    }

    // Give the nodes a position.
    RBVector disabledPositions(nn,false);
    for (uint i=0;i<nn;i++)
    {
        disabledPositions[i] = isHeld(i) && !this->wallNodes[i];
    }
    this->solvedNodes.resize(nn,false);
    uint nextPosition = 0;
    for (uint i=0;i<nn;i++)
    {
        this->solvedNodes[i] = !disabledPositions[i];
        nodeBook.setValue(i,disabledPositions[i] ? RConstants::eod : nextPosition++);
    }

    // Values of the fluid, results contain values of walls. Before the first solution they are the same as in neighbour nodes.
    this->wallValues = nodeValues;
    const bool hasFluidValues = (this->fluidValues.size() == nn);
    auto hasWallValue = [&](uint nodeID)
    {
        return (this->wallNodes[nodeID] || (lawFaceNodes[nodeID] && !disabledPositions[nodeID] && sourceNodes[nodeID]));
    };
    for (uint i=0;i<nn;i++)
    {
        if (hasFluidValues && lawFaceNodes[i] && !disabledPositions[i])
        {
            nodeValues[i] = this->fluidValues[i];
            continue;
        }
        if (!hasWallValue(i))
        {
            continue;
        }
        double sum = 0.0;
        uint count = 0;
        for (uint volumeElementID : nodeToVolumeElements[i])
        {
            const RElement &rVolumeElement = rModel.getElement(volumeElementID);
            for (uint k=0;k<rVolumeElement.size();k++)
            {
                const uint nodeID = rVolumeElement.getNodeId(k);
                if (!hasWallValue(nodeID))
                {
                    sum += this->wallValues[nodeID];
                    count++;
                }
            }
        }
        if (count > 0)
        {
            nodeValues[i] = sum / double(count);
        }
    }
}

double RTurbulentMixing::findTotalConductivity(uint elementID, double conductivity) const
{
    return (elementID < this->totalConductivity.size()) ? this->totalConductivity[elementID] : conductivity;
}

void RTurbulentMixing::addWallTerms(const RModel &rModel, uint elementID, double timeStepSize, RRMatrix &Ae, RRVector &be) const
{
    if (!this->isWall(elementID))
    {
        return;
    }
    const RElement &rElement = rModel.getElement(elementID);
    double area = 0.0;
    if (!rElement.findArea(rModel.getNodes(),area))
    {
        return;
    }
    const double weight = timeStepSize * this->surfaceCoefficient[elementID] * area / double(rElement.size());
    for (uint m=0;m<rElement.size();m++)
    {
        const uint nodeID = rElement.getNodeId(m);
        if (this->wallNodes[nodeID])
        {
            Ae[m][m] += weight;
            be[m] += weight * this->wallValues[nodeID];
        }
    }
}

void RTurbulentMixing::moveSourceToFluid(uint elementID, double &sink, double &source) const
{
    if (elementID >= this->surfaceCoefficient.size() || !(this->surfaceCoefficient[elementID] > 0.0) || this->isWall(elementID))
    {
        return;
    }
    // Flux is the same on both sides of the wall value Tw: source - sink*Tw = h*(Tw - T)
    const double share = this->surfaceCoefficient[elementID] / (this->surfaceCoefficient[elementID] + sink);
    sink *= share;
    source *= share;
}

void RTurbulentMixing::applyWallValues(const RModel &rModel, const RRVector &sinks, const RRVector &sources, RRVector &nodeValues) const
{
    RRVector nodeValue(nodeValues.size(),0.0);
    RRVector nodeArea(nodeValues.size(),0.0);
    for (uint i=0;i<this->surfaceCoefficient.size();i++)
    {
        const double h = this->surfaceCoefficient[i];
        if (!(h > 0.0) || this->isWall(i))
        {
            continue;
        }
        const RElement &rElement = rModel.getElement(i);
        double area = 0.0;
        if (!rElement.findArea(rModel.getNodes(),area))
        {
            continue;
        }
        for (uint m=0;m<rElement.size();m++)
        {
            const uint nodeID = rElement.getNodeId(m);
            nodeValue[nodeID] += area * (sources[i] + h * nodeValues[nodeID]) / (h + sinks[i]);
            nodeArea[nodeID] += area;
        }
    }
    for (uint i=0;i<nodeValues.size();i++)
    {
        if (nodeArea[i] > 0.0 && this->solvedNodes[i])
        {
            nodeValues[i] = nodeValue[i] / nodeArea[i];
        }
    }

    for (uint i=0;i<this->wallNodes.size();i++)
    {
        if (this->wallNodes[i])
        {
            nodeValues[i] = this->wallValues[i];
        }
    }
}

void RTurbulentMixing::clearWalls()
{
    this->surfaceCoefficient.clear();
    this->totalCoefficient.clear();
    this->wallFaces.clear();
    this->wallNodes.clear();
    this->solvedNodes.clear();
    this->wallValues.clear();
}

double RTurbulentMixing::findWallGradient(const RModel &rModel, uint faceID, uint volumeElementID, const RElementShapeDerivation &shapeDerivation)
{
    const RElement &rFace = rModel.getElement(faceID);
    const RElement &rVolumeElement = rModel.getElement(volumeElementID);

    RR3Vector normal(0.0,0.0,0.0);
    if (!rFace.findNormal(rModel.getNodes(),normal[0],normal[1],normal[2]))
    {
        return 0.0;
    }
    normal.normalize();

    const uint nInp = RElement::hasConstantDerivative(rVolumeElement.getType()) ? 1 : RElement::getNIntegrationPoints(rVolumeElement.getType());
    double gradient = 0.0;
    for (uint m=0;m<rVolumeElement.size();m++)
    {
        if (rFace.hasNodeId(rVolumeElement.getNodeId(m)))
        {
            continue;
        }
        for (uint k=0;k<nInp;k++)
        {
            const RRMatrix &B = shapeDerivation.getDerivative(k);
            gradient += (B[m][0]*normal[0] + B[m][1]*normal[1] + B[m][2]*normal[2]) / double(nInp);
        }
    }
    // Orientation of the face does not matter
    return std::fabs(gradient);
}
