#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <vector>

#include <omp.h>

#include "rsolverfluid.h"
#include "rsolverfluidheat.h"
#include "rsolverheat.h"
#include "rmatrixsolver.h"

class FluidHeatMatrixContainer
{
    public:

        bool initialized;

        // Element level matricies integrated over the element
        RRMatrix me;    // m (heat capacity)
        RRMatrix ce;    // c (advection, stabilized)
        RRMatrix ke;    // k (conduction)

        // Element level vectors integrated over the element
        RRVector fv;    // f (heat source, stabilized)
        // Derivative of shape functions along the flow
        RRVector sv;

    public:

        FluidHeatMatrixContainer() : initialized(false)
        {

        }

        void resize(uint nen)
        {
            this->me.resize(nen,nen,0.0);
            this->ce.resize(nen,nen,0.0);
            this->ke.resize(nen,nen,0.0);

            this->fv.resize(nen,0.0);
            this->sv.resize(nen,0.0);

            this->initialized = true;
        }

        void clear()
        {
            this->me.fill(0.0);
            this->ce.fill(0.0);
            this->ke.fill(0.0);

            this->fv.fill(0.0);
            this->sv.fill(0.0);
        }
};

const QString RSolverFluidHeat::wallHeatTransferCoefficientKey("fluid-wall-heat-transfer-coefficient");
const QString RSolverFluidHeat::wallFluidTemperatureKey("fluid-wall-fluid-temperature");

RSolverFluidHeat::RSolverFluidHeat(RModel *pModel, const QString &modelFileName, const QString &convergenceFileName, RSolverSharedData &sharedData)
    : RSolverGeneric(pModel,modelFileName,convergenceFileName,sharedData)
    , temperaturePreviousTimeStep(RConstants::eod)
    , streamVelocity(1.0)
    , cvgT(0.0)
    , wallCoupled(false)
    , wallRelaxation(1.0)
    , statsCounter(0)
    , statsOldResidual(0.0)
{
    this->problemType = R_PROBLEM_FLUID_HEAT;
}

RSolverFluidHeat::~RSolverFluidHeat()
{
    this->clearShapeDerivatives();
}

bool RSolverFluidHeat::hasConverged() const
{
    // Without walls held at the solid temperature there is nothing to iterate
    // on - one solve is the answer.
    if (!this->wallCoupled)
    {
        return true;
    }
    // A task group with no convergence value runs all of its iterations.
    if (this->taskCvgValue <= 0.0)
    {
        return false;
    }
    // The first coupled pass has no previous one to compare against.
    if (this->taskIteration < 1)
    {
        return false;
    }
    return (this->cvgT < this->taskCvgValue);
}

double RSolverFluidHeat::findTemperatureScale() const
{
    return 1.0;
}

void RSolverFluidHeat::generateNodeHeatVector()
{
    RBVector heatSetValues;
    // The Heat boundary condition prescribes the total heat input for the whole
    // entity - it is spread over the entity measure to give the source density.
    this->generateHeatVector(this->elementHeat,heatSetValues);

    // Heat of a face of the fluid is given per area. It enters through the face, it is not a source in the
    // volume around it.
    this->elementWallHeat.resize(this->pModel->getNElements());
    this->elementWallHeat.fill(0.0);
    RRVector radiationTemperature;
    this->findRadiationCoefficient(this->nodeTemperature,this->elementWallSink,radiationTemperature);
    this->heatedNodes.resize(this->pModel->getNNodes());
    this->heatedNodes.fill(false);
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        if (!this->volumeFaces[i])
        {
            this->elementWallSink[i] = 0.0;
            continue;
        }
        this->elementWallHeat[i] = this->elementRadiativeHeat[i] + (heatSetValues[i] ? this->elementHeat[i] : 0.0)
                                 + this->elementWallSink[i] * radiationTemperature[i];
        heatSetValues[i] = false;
        if (this->elementWallHeat[i] != 0.0)
        {
            const RElement &rElement = this->pModel->getElement(i);
            for (uint j=0;j<rElement.size();j++)
            {
                this->heatedNodes[rElement.getNodeId(j)] = true;
            }
        }
    }

    this->nodeHeat.fill(0.0); // Heat on node is meant as an input - needs to be cleared
    this->pModel->convertElementToNodeVector(this->elementHeat,heatSetValues,this->nodeHeat,true);

    RRVector qv(this->pModel->getNNodes(),0.0);
    RUVector qc(this->pModel->getNNodes(),0);

    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        double q = this->elementJouleHeat[i] + (this->volumeFaces[i] ? 0.0 : this->elementRadiativeHeat[i]);

        if (q == 0.0)
        {
            continue;
        }

        const RElement &rElement(this->pModel->getElement(i));
        for (uint j=0;j<rElement.size();j++)
        {
            qv[rElement.getNodeId(j)] += q;
            qc[rElement.getNodeId(j)]++;
        }
    }

    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        if (qc[i] == 0)
        {
            continue;
        }
        this->nodeHeat[i] += qv[i] / double(qc[i]);
    }
}

void RSolverFluidHeat::findWallElements()
{
    this->wallFluidElements.resize(this->pModel->getNElements());
    this->wallFluidElements.fill(RConstants::eod);
    this->wallNodes.resize(this->pModel->getNNodes());
    this->wallNodes.fill(false);

    // The relaxation starts over with every task run - every time step.
    this->wallTemperature.clear();
    this->wallResidual.clear();
    this->wallRelaxation = 1.0;

    // Index fluid volume elements by node so the search below stays local.
    std::vector<std::vector<uint>> nodeToFluidElements(this->pModel->getNNodes());
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (!this->computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            continue;
        }
        for (uint j=0;j<rElement.size();j++)
        {
            nodeToFluidElements[rElement.getNodeId(j)].push_back(i);
        }
    }

    // A wall is a surface element carrying the Forced convection condition whose
    // nodes are all shared with a fluid volume element - the mesh is conformal,
    // so the fluid element behind the wall contains the whole face.
    for (uint i=0;i<this->pModel->getNSurfaces();i++)
    {
        const RSurface &rSurface = this->pModel->getSurface(i);
        if (!rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_CONVECTION_FORCED))
        {
            continue;
        }

        for (uint j=0;j<rSurface.size();j++)
        {
            uint elementID = rSurface.get(j);
            const RElement &rElement = this->pModel->getElement(elementID);

            for (uint fluidElementID : nodeToFluidElements[rElement.getNodeId(0)])
            {
                const RElement &rFluidElement = this->pModel->getElement(fluidElementID);
                uint nNodesFound = 0;
                for (uint k=0;k<rElement.size();k++)
                {
                    if (rFluidElement.hasNodeId(rElement.getNodeId(k)))
                    {
                        nNodesFound++;
                    }
                }
                if (nNodesFound == rElement.size())
                {
                    this->wallFluidElements[elementID] = fluidElementID;
                    for (uint k=0;k<rElement.size();k++)
                    {
                        this->wallNodes[rElement.getNodeId(k)] = true;
                    }
                    break;
                }
            }
        }
    }
}

void RSolverFluidHeat::applyWallTemperature()
{
    this->wallCoupled = false;
    this->coupledWallNodes.resize(this->pModel->getNNodes());
    this->coupledWallNodes.fill(false);

    if (this->solidNodeTemperature.size() != this->pModel->getNNodes())
    {
        return;
    }

    // A node prescribed explicitly keeps its value - the solid temperature only
    // replaces the adiabatic wall.
    RBVector disabledPositions(this->nodeBook.size(),false);
    RBVector &coupledNodes = this->coupledWallNodes;
    for (uint i=0;i<this->nodeBook.size();i++)
    {
        uint position = 0;
        if (!this->nodeBook.getValue(i,position))
        {
            disabledPositions[i] = true;
        }
        else if (this->wallNodes[i])
        {
            disabledPositions[i] = true;
            coupledNodes[i] = true;
            this->wallCoupled = true;
        }
    }

    if (!this->wallCoupled)
    {
        return;
    }

    RSolverGeneric::rebuildNodeBook(this->nodeBook,disabledPositions);

    if (this->wallTemperature.size() != this->pModel->getNNodes())
    {
        // First coupled pass - take the solid temperature as it is.
        this->wallTemperature = this->solidNodeTemperature;
    }
    else
    {
        // Aitken relaxation. With the residual r = T_solid - T_wall of this pass
        // and of the previous one, the factor is updated as
        //
        //   w = -w * (r_old . (r - r_old)) / |r - r_old|^2
        //
        // which is the secant step of the fixed point iteration - exact for a
        // linear problem, where it lands on the coupled solution at once.
        RRVector residual(this->pModel->getNNodes(),0.0);
        for (uint i=0;i<residual.size();i++)
        {
            if (coupledNodes[i])
            {
                residual[i] = this->solidNodeTemperature[i] - this->wallTemperature[i];
            }
        }

        if (this->wallResidual.size() == residual.size())
        {
            double numerator = 0.0;
            double denominator = 0.0;
            for (uint i=0;i<residual.size();i++)
            {
                double dr = residual[i] - this->wallResidual[i];
                numerator += this->wallResidual[i] * dr;
                denominator += dr * dr;
            }
            if (denominator > RConstants::eps * RConstants::eps)
            {
                // Bounded, so one noisy pass can not throw the walls far off.
                const double maxRelaxation = 100.0;
                this->wallRelaxation = std::clamp(-this->wallRelaxation * numerator / denominator,-maxRelaxation,maxRelaxation);
            }
        }
        this->wallResidual = residual;

        for (uint i=0;i<residual.size();i++)
        {
            if (coupledNodes[i])
            {
                this->wallTemperature[i] = std::max(this->wallTemperature[i] + this->wallRelaxation * residual[i],0.0);
            }
        }
    }

    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        if (coupledNodes[i])
        {
            this->nodeTemperature[i] = this->wallTemperature[i];
        }
    }
}

void RSolverFluidHeat::computeWallHeatTransfer()
{
    this->elementWallHtc.resize(this->pModel->getNElements());
    this->elementWallHtc.fill(-1.0);
    this->elementWallHtt.resize(this->pModel->getNElements());
    this->elementWallHtt.fill(0.0);

    // With the gradient of the fluid element g_i = dN_i/dn along the wall normal
    // pointing into the fluid, and the wall nodes all at T_w, the heat flux
    // leaving the solid is
    //
    //   q = -k * sum_i(g_i * T_i) = k * G * (T_w - T_ref)
    //
    // where the sum runs over the nodes off the wall, G = sum_i(g_i) and
    // T_ref = sum_i(g_i * T_i) / G - the derivatives of all nodes sum to zero.
    // For a linear tetrahedron G is the reciprocal of its height over the wall
    // and T_ref the temperature of the node opposite, so h = k * G is exactly the
    // conductance of the first fluid element.
    //
    // That gradient is only first order accurate in a thin boundary layer. Once
    // the walls are held at the solid temperature, the flux is instead taken
    // from the residual of the fluid system at the wall nodes - the flux a
    // single solve of both domains would see - and T_ref is set so that the same
    // conductance reproduces it:
    //
    //   T_ref = T_w - q / h
    //
    // The conductance is kept as the coefficient either way. It is what the
    // heat solver couples the wall through, and a value close to the true
    // sensitivity of the fluid flux keeps the alternation of the two solves
    // short.
    RRVector nodeFlux;
    if (this->wallCoupled)
    {
        nodeFlux = this->computeWallReaction();

        // Turn the nodal heat into a flux density with the wall area lumped to
        // the nodes.
        RRVector nodeArea(this->pModel->getNNodes(),0.0);
        for (uint i=0;i<this->pModel->getNElements();i++)
        {
            if (this->wallFluidElements[i] == RConstants::eod)
            {
                continue;
            }
            const RElement &rWallElement = this->pModel->getElement(i);
            double area = 0.0;
            if (!rWallElement.findArea(this->pModel->getNodes(),area))
            {
                continue;
            }
            for (uint j=0;j<rWallElement.size();j++)
            {
                nodeArea[rWallElement.getNodeId(j)] += area / double(rWallElement.size());
            }
        }
        for (uint i=0;i<nodeFlux.size();i++)
        {
            nodeFlux[i] = (nodeArea[i] > 0.0) ? nodeFlux[i] / nodeArea[i] : 0.0;
        }
    }

    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        uint fluidElementID = this->wallFluidElements[i];
        if (fluidElementID == RConstants::eod || !this->shapeDerivations[fluidElementID])
        {
            continue;
        }

        const RElement &rWallElement = this->pModel->getElement(i);
        const RElement &rFluidElement = this->pModel->getElement(fluidElementID);

        RR3Vector normal;
        if (!rWallElement.findNormal(this->pModel->getNodes(),normal[0],normal[1],normal[2]))
        {
            continue;
        }

        RR3Vector wallCenter;
        RR3Vector fluidCenter;
        rWallElement.findCenter(this->pModel->getNodes(),wallCenter[0],wallCenter[1],wallCenter[2]);
        rFluidElement.findCenter(this->pModel->getNodes(),fluidCenter[0],fluidCenter[1],fluidCenter[2]);
        RR3Vector inward;
        RR3Vector::subtract(fluidCenter,wallCenter,inward);
        if (RR3Vector::dot(normal,inward) < 0.0)
        {
            normal *= -1.0;
        }

        // Derivatives averaged over the element - exact for the constant
        // derivative elements, the element centre value for the others.
        uint nInp = RElement::hasConstantDerivative(rFluidElement.getType()) ? 1 : RElement::getNIntegrationPoints(rFluidElement.getType());

        double G = 0.0;
        double GT = 0.0;
        for (uint m=0;m<rFluidElement.size();m++)
        {
            uint nodeID = rFluidElement.getNodeId(m);
            if (rWallElement.hasNodeId(nodeID))
            {
                continue;
            }
            double g = 0.0;
            for (uint k=0;k<nInp;k++)
            {
                const RRMatrix &B = this->shapeDerivations[fluidElementID]->getDerivative(k);
                g += (B[m][0]*normal[0] + B[m][1]*normal[1] + B[m][2]*normal[2]) / double(nInp);
            }
            G += g;
            GT += g * this->nodeTemperature[nodeID];
        }

        if (G <= RConstants::eps)
        {
            continue;
        }

        // In a turbulent flow it is the conductance of the layer given by the law of the wall
        this->elementWallHtc[i] = this->turbulentMixing.isWall(i)
                                ? this->turbulentMixing.getTotalCoefficient(i)
                                : this->turbulentMixing.findTotalConductivity(fluidElementID,this->elementConduction[fluidElementID]) * G;
        this->elementWallHtt[i] = GT / G;

        if (!this->wallCoupled)
        {
            continue;
        }

        bool coupled = true;
        double wallTemperature = 0.0;
        double wallFlux = 0.0;
        for (uint j=0;j<rWallElement.size();j++)
        {
            uint nodeID = rWallElement.getNodeId(j);
            coupled = coupled && this->coupledWallNodes[nodeID];
            wallTemperature += (this->turbulentMixing.isWallNode(nodeID) ? this->turbulentMixing.getWallValue(nodeID) : this->nodeTemperature[nodeID])
                             / double(rWallElement.size());
            wallFlux += nodeFlux[nodeID] / double(rWallElement.size());
        }
        if (coupled)
        {
            this->elementWallHtt[i] = wallTemperature - wallFlux / this->elementWallHtc[i];
        }
    }
}

RRVector RSolverFluidHeat::computeWallReaction()
{
    RRVector reaction(this->pModel->getNNodes(),0.0);

    bool unsteady = this->pModel->getTimeSolver().getEnabled();

    // The element matrices of a transient solve are built against the previous
    // time level, so it is put back for the rebuild.
    RRVector nodeTemperatureNew(this->nodeTemperature);
    if (unsteady && this->nodeTemperatureOld.size() == this->nodeTemperature.size())
    {
        this->nodeTemperature = this->nodeTemperatureOld;
    }

    RMatrixManager<FluidHeatMatrixContainer> matrixManager;

    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (!this->computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            continue;
        }

        bool touchesWall = false;
        for (uint j=0;j<rElement.size() && !touchesWall;j++)
        {
            touchesWall = this->coupledWallNodes[rElement.getNodeId(j)];
        }
        if (!touchesWall)
        {
            continue;
        }

        uint nen = rElement.size();
        RRMatrix Ae(nen,nen,0.0);
        RRVector be(nen,0.0);
        this->computeElement(i,Ae,be,matrixManager);

        for (uint m=0;m<nen;m++)
        {
            uint nodeID = rElement.getNodeId(m);
            if (!this->coupledWallNodes[nodeID])
            {
                continue;
            }
            double r = -be[m];
            for (uint n=0;n<nen;n++)
            {
                r += Ae[m][n] * nodeTemperatureNew[rElement.getNodeId(n)];
            }
            reaction[nodeID] += r;
        }
    }

    this->nodeTemperature = nodeTemperatureNew;

    // A transient system is the heat balance over one time step.
    if (unsteady)
    {
        double dt = this->pModel->getTimeSolver().getCurrentTimeStepSize();
        if (dt > 0.0)
        {
            reaction *= 1.0 / dt;
        }
    }

    return reaction;
}

void RSolverFluidHeat::storeSharedData()
{
    this->RSolverGeneric::storeSharedData();

    // Shared in SI units - the heat solver works in scales of its own.
    double htcScale = this->scales.findScaleFactor(R_VARIABLE_HEAT_TRANSFER_COEFFICIENT);
    double temperatureScale = this->scales.findScaleFactor(R_VARIABLE_TEMPERATURE);

    RRVector htc(this->elementWallHtc);
    RRVector htt(this->elementWallHtt);
    for (uint i=0;i<htc.size();i++)
    {
        if (htc[i] >= 0.0)
        {
            htc[i] /= htcScale;
            htt[i] /= temperatureScale;
        }
    }

    this->pSharedData->addData(RSolverFluidHeat::wallHeatTransferCoefficientKey,htc);
    this->pSharedData->addData(RSolverFluidHeat::wallFluidTemperatureKey,htt);
}

void RSolverFluidHeat::recoverSharedData()
{
    this->RSolverGeneric::recoverSharedData();

    this->solidNodeTemperature.clear();
    if (this->pSharedData->hasData(RSolverHeat::solidNodeTemperatureKey,this->pModel->getNNodes()))
    {
        this->solidNodeTemperature = this->pSharedData->findData(RSolverHeat::solidNodeTemperatureKey);
        this->solidNodeTemperature *= this->scales.findScaleFactor(R_VARIABLE_TEMPERATURE);
    }
}

void RSolverFluidHeat::initialize()
{
}

void RSolverFluidHeat::updateScales()
{
    this->scales.setMetre(this->findMeshScale());
    this->scales.setKelvin(this->findTemperatureScale());
}

void RSolverFluidHeat::recover()
{
    this->recoveryStopWatch.reset();
    this->recoveryStopWatch.resume();
    this->recoverVariable(R_VARIABLE_TEMPERATURE,
                          R_VARIABLE_APPLY_NODE,
                          this->pModel->getNNodes(),
                          0,
                          this->nodeTemperature,
                          RVariable::getInitValue(R_VARIABLE_TEMPERATURE));
    this->recoverVariable(R_VARIABLE_HEAT,
                          R_VARIABLE_APPLY_ELEMENT,
                          this->pModel->getNElements(),
                          0,
                          this->elementHeat,
                          0.0);
    this->recoverVariable(R_VARIABLE_HEAT_RADIATION,
                          R_VARIABLE_APPLY_ELEMENT,
                          this->pModel->getNElements(),
                          0,
                          this->elementRadiativeHeat,
                          0.0);
    this->recoverVariable(R_VARIABLE_JOULE_HEAT,
                          R_VARIABLE_APPLY_ELEMENT,
                          this->pModel->getNElements(),
                          0,
                          this->elementJouleHeat,
                          0.0);

    this->recoverVariable(R_VARIABLE_VELOCITY,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),0,this->nodeVelocity.x,0.0);
    this->recoverVariable(R_VARIABLE_VELOCITY,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),1,this->nodeVelocity.y,0.0);
    this->recoverVariable(R_VARIABLE_VELOCITY,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),2,this->nodeVelocity.z,0.0);
    this->recoveryStopWatch.pause();
}

void RSolverFluidHeat::prepare()
{
    RLogger::info("Building matrix system\n");
    RLogger::indent();

    this->buildStopWatch.reset();
    this->assemblyStopWatch.reset();

    RBVector temperatureSetValues;

    if (this->taskIteration == 0 || this->meshChanged || this->wallFluidElements.size() != this->pModel->getNElements())
    {
        this->findWallElements();
    }
    if (this->taskIteration == 0 || this->meshChanged || this->boundaryFaces.size() != this->pModel->getNElements())
    {
        this->findBoundaryFaces();
    }

    // Rebuilt on every pass - the wall nodes leave the system once the heat
    // solver has provided a solid temperature for them.
    this->generateNodeBook(R_PROBLEM_FLUID_HEAT);

    this->generateNodeVariableVector(R_VARIABLE_TEMPERATURE,this->elementTemperature,temperatureSetValues,this->nodeTemperature,this->firstRun,this->firstRun);

    this->generateMaterialVecor(RMaterialProperty::ThermalConductivity,this->elementConduction);
    this->generateMaterialVecor(RMaterialProperty::HeatCapacity,this->elementCapacity);
    this->generateMaterialVecor(RMaterialProperty::Density,this->elementDensity);

    if (this->meshChanged)
    {
        this->clearShapeDerivatives();
        this->computeShapeDerivatives();
        this->turbulentMixing.meshChanged();
    }

    if (RTurbulentMixing::isAvailable(*this->pModel))
    {
        RLogger::info("Heat is carried also by eddies, turbulent Prandtl number is %g\n",RTurbulentMixing::prandtlNumber);
    }
    RRVector elementViscosity;
    this->generateMaterialVecor(RMaterialProperty::DynamicViscosity,elementViscosity);
    this->turbulentMixing.addToConductivity(*this->pModel,
                                            this->computableElements,
                                            elementViscosity,
                                            this->elementCapacity,
                                            RTurbulentMixing::prandtlNumber,
                                            this->elementConduction);

    this->generateNodeHeatVector();

    this->applyWallTemperature();
    this->turbulentMixing.releaseWalls(*this->pModel,
                                       this->problemType,
                                       this->computableElements,
                                       this->shapeDerivations,
                                       this->heatedNodes,
                                       this->nodeBook,
                                       this->nodeTemperature);

    this->nodeTemperatureIterate = this->nodeTemperature;
    this->restorePreviousTimeStep(this->nodeTemperature,this->nodeTemperaturePrevious,this->temperaturePreviousTimeStep);

    this->findExtremeNodes();

    if (this->taskIteration == 0)
    {
        this->streamVelocity = RSolverFluid::computeStreamVelocity(*this->pModel,this->nodeVelocity,false);
    }

    uint nEnabled = this->nodeBook.getNEnabled();

    this->A.clear();
    this->A.setNRows(nEnabled);
    this->A.reserveNColumns(30);
    this->b.resize(nEnabled);
    this->x.resize(nEnabled);
    this->b.fill(0.0);
    this->x.fill(0.0);

    int np = omp_get_max_threads();

    QVector<RSparseMatrix> Ap;
    Ap.resize(np);
    QVector<RRVector> bp;
    bp.resize(np);

    for (int i=0;i<np;i++)
    {
        Ap[i].setNRows(nEnabled);
        Ap[i].reserveNColumns(30);
        bp[i].resize(nEnabled);
        bp[i].fill(0.0);
    }

    std::atomic<bool> abort{false};

    RMatrixManager<FluidHeatMatrixContainer> matrixManager;

    this->buildStopWatch.resume();

    // Compute element matrices
    #pragma omp parallel for default(shared) private(matrixManager)
    for (int64_t i=0;i<int64_t(this->pModel->getNElements());i++)
    {
        uint elementID = i;

        const RElement &element = this->pModel->getElement(elementID);

        if (abort.load(std::memory_order_relaxed))
        {
            continue;
        }
        try
        {
            uint nen = element.size();

            RRMatrix Ae(nen,nen,0.0);
            RRVector be(nen,0.0);

            if (R_ELEMENT_TYPE_IS_VOLUME(element.getType()))
            {
                if (!this->computableElements[elementID])
                {
                    continue;
                }
                this->computeElement(elementID,Ae,be,matrixManager);
            }
            else if (R_ELEMENT_TYPE_IS_SURFACE(element.getType()))
            {
                if (this->boundaryFaces[elementID])
                {
                    this->computeSurfaceElement(elementID,Ae,be);
                }
                const RTimeSolver &rTimeSolver = this->pModel->getTimeSolver();
                const double timeStepSize = rTimeSolver.getEnabled() ? rTimeSolver.getCurrentTimeStepSize() : 1.0;
                this->turbulentMixing.addWallTerms(*this->pModel,elementID,timeStepSize,Ae,be);

                // Temperature of a wall is prescribed, heat can not change it
                double area = 0.0;
                double wallHeat = this->elementWallHeat[elementID];
                double wallSink = this->elementWallSink[elementID];
                if ((wallHeat != 0.0 || wallSink != 0.0) && !this->turbulentMixing.isWall(elementID) &&
                    element.findArea(this->pModel->getNodes(),area))
                {
                    this->turbulentMixing.moveSourceToFluid(elementID,wallSink,wallHeat);
                    for (uint m=0;m<nen;m++)
                    {
                        Ae[m][m] += timeStepSize * wallSink * area / double(nen);
                        be[m] += timeStepSize * wallHeat * area / double(nen);
                    }
                }
            }
            this->assemblyMatrix(elementID,Ae,be,Ap[omp_get_thread_num()],bp[omp_get_thread_num()]);
        }
        catch (const RError &rError)
        {
            #pragma omp critical
            {
                RLogger::error("%s\n",rError.getMessage().toUtf8().constData());
                abort = true;
            }
        }
    }

    this->buildStopWatch.pause();
    this->assemblyStopWatch.resume();

#pragma omp parallel for default(shared)
    for (int64_t i=0;i<int64_t(this->A.getNRows());i++)
    {
        for (int j=0;j<np;j++)
        {
            this->A.getVector(uint(i)).addVector(Ap[j].getVector(uint(i)));
            this->b[uint(i)] += bp[j][uint(i)];
        }
    }

    this->assemblyStopWatch.pause();

    if (abort)
    {
        RLogger::unindent();
        throw RError(RError::Type::Application,R_ERROR_REF,"Failed to prepare matrix system.");
    }

    RLogger::unindent();
}

void RSolverFluidHeat::solve()
{
    RLogger::info("Solving matrix system\n");
    RLogger::indent();

    this->solverStopWatch.reset();
    this->solverStopWatch.resume();

    try
    {
        RLogger::indent();
        RMatrixSolver matrixSolver(this->pModel->getMatrixSolverConf(RMatrixSolverConf::GMRES));
        matrixSolver.solve(this->A,this->b,this->x,R_MATRIX_PRECONDITIONER_JACOBI,1);
        RLogger::unindent();
    }
    catch (const RError &)
    {
        RLogger::unindent();
        throw;
    }

    this->solverStopWatch.pause();

    this->nodeTemperature.resize(this->pModel->getNNodes(),0.0);

    this->updateStopWatch.reset();
    this->updateStopWatch.resume();

    // Kept for the wall reaction, whose element matrices are built against it.
    this->nodeTemperatureOld = this->nodeTemperature;

    // Relative size of the change - ||dT|| / ||T|| - so it can be compared
    // against the convergence value of the task group.
    double dtNorm = 0.0;
    double tNorm = 0.0;

    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        uint position = 0;
        if (this->nodeBook.getValue(i,position))
        {
            double t = std::max(this->x[position],0.0);
            double dt = t - this->nodeTemperatureIterate[i];
            dtNorm += dt*dt;
            tNorm += t*t;
            this->nodeTemperature[i] = t;
        }
    }

    this->turbulentMixing.setFluidValues(this->nodeTemperature);

    this->cvgT = (tNorm > 0.0) ? std::sqrt(dtNorm/tNorm) : 0.0;

    this->updateStopWatch.pause();

    RLogger::unindent();
}

void RSolverFluidHeat::process()
{
    double Qx;
    double Qy;
    double Qz;

    // Initialize heat flux vector vector
    this->elementHeatFlux.resize(this->pModel->getNElements(),RR3Vector(0.0,0.0,0.0));

    // Process volume elements.
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        uint elementID = i;
        const RElement &element = this->pModel->getElement(elementID);
        if (!R_ELEMENT_TYPE_IS_VOLUME(element.getType()) || !this->computableElements[elementID])
        {
            continue;
        }

        uint nInp = RElement::getNIntegrationPoints(element.getType());
        RRMatrix B(element.size(),3);

        Qx = Qy = Qz = 0.0;

        B.fill(0.0);

        // Conduction
        for (uint k=0;k<nInp;k++)
        {
            const RElementShapeFunction &shapeFunc = RElement::getShapeFunction(element.getType(),k);
            const RRMatrix &dN = shapeFunc.getDN();
            RRMatrix J, Rt;
            double detJ = this->pModel->getElement(elementID).findJacobian(this->pModel->getNodes(),k,J,Rt);

            for (uint m=0;m<dN.getNRows();m++)
            {
                B[m][0] += (dN[m][0]*J[0][0] + dN[m][1]*J[0][1] + dN[m][2]*J[0][2]) * detJ / double(nInp);
                B[m][1] += (dN[m][0]*J[1][0] + dN[m][1]*J[1][1] + dN[m][2]*J[1][2]) * detJ / double(nInp);
                B[m][2] += (dN[m][0]*J[2][0] + dN[m][1]*J[2][1] + dN[m][2]*J[2][2]) * detJ / double(nInp);
            }
        }

        for (uint m=0;m<element.size();m++)
        {
            uint nodeID = element.getNodeId(m);

            Qx -= B[m][0] * this->elementConduction[elementID] * this->nodeTemperature[nodeID];
            Qy -= B[m][1] * this->elementConduction[elementID] * this->nodeTemperature[nodeID];
            Qz -= B[m][2] * this->elementConduction[elementID] * this->nodeTemperature[nodeID];
        }

        this->elementHeatFlux[elementID][0] = Qx;
        this->elementHeatFlux[elementID][1] = Qy;
        this->elementHeatFlux[elementID][2] = Qz;
    }

    this->computeWallHeatTransfer();
}

void RSolverFluidHeat::store()
{
    RLogger::info("Storing results\n");
    RLogger::indent();

    // Temperature
    uint temperaturePos = this->pModel->findVariable(R_VARIABLE_TEMPERATURE);
    if (temperaturePos == RConstants::eod)
    {
        temperaturePos = this->pModel->addVariable(R_VARIABLE_TEMPERATURE);
        this->pModel->getVariable(temperaturePos).getVariableData().setMinMaxDisplayValue(
                    RStatistics::findMinimumValue(this->nodeTemperature),
                    RStatistics::findMaximumValue(this->nodeTemperature));
    }
    RVariable &temperature =  this->pModel->getVariable(temperaturePos);

    // Nodes of walls hold temperature of the fluid next to the wall
    RRVector temperatureValues(this->nodeTemperature);
    this->turbulentMixing.applyWallValues(*this->pModel,this->elementWallSink,this->elementWallHeat,temperatureValues);

    temperature.setApplyType(R_VARIABLE_APPLY_NODE);
    temperature.resize(1,this->pModel->getNNodes());
    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        temperature.setValue(0,i,temperatureValues[i]);
    }

    // Heat flux
    uint heatFluxPos = this->pModel->findVariable(R_VARIABLE_HEAT_FLUX);
    if (heatFluxPos == RConstants::eod)
    {
        heatFluxPos = this->pModel->addVariable(R_VARIABLE_HEAT_FLUX);
        this->pModel->getVariable(heatFluxPos).getVariableData().setMinMaxDisplayValue(
                    RStatistics::findMinimumMagnitude(this->elementHeatFlux),
                    RStatistics::findMaximumMagnitude(this->elementHeatFlux));
    }
    RVariable &heatFlux =  this->pModel->getVariable(heatFluxPos);

    heatFlux.setApplyType(R_VARIABLE_APPLY_ELEMENT);
    heatFlux.resize(3,this->pModel->getNElements());
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        heatFlux.setValue(0,i,this->elementHeatFlux[i][0]);
        heatFlux.setValue(1,i,this->elementHeatFlux[i][1]);
        heatFlux.setValue(2,i,this->elementHeatFlux[i][2]);
    }

    RLogger::unindent();
}

void RSolverFluidHeat::statistics()
{
    double scale = std::pow(this->scales.getSecond(),2) / this->scales.getKilogram();
    double residual = RRVector::euclideanNorm(this->b)*scale;
    double convergence = residual - this->statsOldResidual;
    this->statsOldResidual = residual;

    std::vector<RIterationInfoValue> cvgValues;
    cvgValues.push_back(RIterationInfoValue("Solver residual",residual));
    cvgValues.push_back(RIterationInfoValue("Solver convergence",convergence));
    cvgValues.push_back(RIterationInfoValue("Temperature convergence",this->cvgT));

    RIterationInfo::writeToFile(this->convergenceFileName,this->statsCounter,cvgValues);

    this->printStats(R_VARIABLE_TEMPERATURE);
    this->printStats(R_VARIABLE_HEAT_FLUX);
    this->processMonitoringPoints();

    RLogger::info("Convergence:   %-13g\n",residual);
    if (this->wallCoupled)
    {
        RLogger::info("Walls held at the solid temperature - convergence-T: %-13g\n",this->cvgT);
        if (this->taskCvgValue > 0.0)
        {
            RLogger::info("Convergence target: %-13g%s\n",
                          this->taskCvgValue,
                          this->hasConverged() ? " (reached)" : "");
        }
    }
    RLogger::info("Build time:    %9u [ms]\n",this->buildStopWatch.getMiliSeconds());
    RLogger::info("Assembly time: %9u [ms]\n",this->assemblyStopWatch.getMiliSeconds());
    RLogger::info("Solver time:   %9u [ms]\n",this->solverStopWatch.getMiliSeconds());
    RLogger::info("Update time:   %9u [ms]\n",this->updateStopWatch.getMiliSeconds());

    this->statsCounter++;
}

void RSolverFluidHeat::computeShapeDerivatives()
{
    this->shapeDerivations.resize(this->pModel->getNElements(),0);

    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        uint elementID = i;

        const RElement &rElement = this->pModel->getElement(elementID);
        if (R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            if (!this->computableElements[elementID])
            {
                continue;
            }
            if (!this->shapeDerivations[elementID])
            {
                this->shapeDerivations[elementID] = new RElementShapeDerivation(rElement,this->pModel->getNodes(),R_PROBLEM_FLUID);
            }
        }
    }
}

void RSolverFluidHeat::clearShapeDerivatives()
{
    for (uint i=0;i<this->shapeDerivations.size();i++)
    {
        delete this->shapeDerivations[i];
    }
    this->shapeDerivations.clear();
}

void RSolverFluidHeat::computeElement(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidHeatMatrixContainer> &matrixManager)
{
    if (RElement::hasConstantDerivative(this->pModel->getElement(elementID).getType()))
    {
        this->computeElementConstantDerivative(elementID,Ae,be,matrixManager);
    }
    else
    {
        this->computeElementGeneral(elementID,Ae,be,matrixManager);
    }
}

double RSolverFluidHeat::findStabilization(uint elementID, const RRVector &sv, double speed) const
{
    // SUPG stabilization parameter, h / (2*|v|), where h is the element size along the flow. It decreases
    // where conduction alone is strong enough, which is decided by the Peclet number of the element:
    //   Pe = ro * c * |v| * h / (2*k)
    if (speed <= 0.0)
    {
        return 0.0;
    }
    double derivatives = 0.0;
    for (uint m=0;m<sv.getNRows();m++)
    {
        derivatives += std::fabs(sv[m]);
    }
    if (derivatives <= 0.0)
    {
        return 0.0;
    }
    // Derivatives are multiplied by speed
    double h = 2.0 * speed / derivatives;
    double tau = h / (2.0 * speed);
    double k = this->elementConduction[elementID];
    if (k > 0.0)
    {
        double Pe = this->elementDensity[elementID] * this->elementCapacity[elementID] * speed * h / (2.0 * k);
        tau *= std::min(1.0,Pe/3.0);
    }
    return tau;
}

void RSolverFluidHeat::findExtremeNodes()
{
    uint nn = this->pModel->getNNodes();

    this->extremeNodes.resize(nn);
    this->extremeNodes.fill(false);

    if (!this->pModel->getTimeSolver().getEnabled())
    {
        return;
    }

    // Only the previous time level is checked, so that the result does not depend on how many times the time
    // step is solved.
    std::vector<double> lowest(nn,std::numeric_limits<double>::max());
    std::vector<double> highest(nn,std::numeric_limits<double>::lowest());
    double minimum = std::numeric_limits<double>::max();
    double maximum = std::numeric_limits<double>::lowest();

    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (!R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()) || !this->computableElements[i])
        {
            continue;
        }
        for (uint m=0;m<rElement.size();m++)
        {
            uint nodeID = rElement.getNodeId(m);
            minimum = std::min(minimum,this->nodeTemperature[nodeID]);
            maximum = std::max(maximum,this->nodeTemperature[nodeID]);
            for (uint n=0;n<rElement.size();n++)
            {
                if (m != n)
                {
                    double t = this->nodeTemperature[rElement.getNodeId(n)];
                    lowest[nodeID] = std::min(lowest[nodeID],t);
                    highest[nodeID] = std::max(highest[nodeID],t);
                }
            }
        }
    }

    // Rounding errors of a uniform temperature are not extremes.
    const double tolerance = 1.0e-6 * (maximum - minimum);

    for (uint i=0;i<nn;i++)
    {
        uint position = 0;
        // Nodes of walls are heated from outside, they are extremes rightly
        if (lowest[i] <= highest[i] && this->nodeBook.getValue(i,position) &&
            !this->turbulentMixing.isWallNode(i) && !this->heatedNodes[i])
        {
            double t = this->nodeTemperature[i];
            this->extremeNodes[i] = (t < lowest[i] - tolerance || t > highest[i] + tolerance);
        }
    }
}

void RSolverFluidHeat::computeSurfaceElement(unsigned int elementID, RRMatrix &Ae, RRVector &be)
{
    // Backflow - flow entering through a free boundary, typically at a pressure outlet, has no prescribed
    // temperature and differences between nodes of the boundary would grow with time. They are damped by
    //   int( ro * c * max(-v.n,0) * (T - Tm) * w )
    // where Tm is the mean temperature of the face. Uniform temperature is not affected and neither are
    // outflow and walls (v.n >= 0). Nodes with prescribed temperature are eliminated during assembly.
    const RElement &element = this->pModel->getElement(elementID);
    uint nen = element.size();

    Ae.fill(0.0);
    be.fill(0.0);

    double area = 0.0;
    RR3Vector normal(0.0,0.0,0.0);
    if (!element.findArea(this->pModel->getNodes(),area) ||
        !element.findNormal(this->pModel->getNodes(),normal[0],normal[1],normal[2]))
    {
        return;
    }
    normal.normalize();
    if (this->inwardElements[elementID])
    {
        normal *= -1.0;
    }

    double backflow = 0.0;
    for (uint m=0;m<nen;m++)
    {
        uint nodeID = element.getNodeId(m);
        double vn = this->nodeVelocity.x[nodeID] * normal[0]
                  + this->nodeVelocity.y[nodeID] * normal[1]
                  + this->nodeVelocity.z[nodeID] * normal[2];
        backflow += std::max(-vn,0.0) / double(nen);
    }
    if (backflow <= 0.0)
    {
        return;
    }

    uint volumeElementID = this->boundaryFaceVolumes[elementID];
    double ca = this->elementDensity[volumeElementID] * this->elementCapacity[volumeElementID];
    double weight = ca * backflow * area / double(nen);

    bool unsteady = this->pModel->getTimeSolver().getEnabled();
    double alpha = this->pModel->getTimeSolver().getTimeMarchApproximationCoefficient();
    double dt = this->pModel->getTimeSolver().getCurrentTimeStepSize();

    for (uint m=0;m<nen;m++)
    {
        for (uint n=0;n<nen;n++)
        {
            double value = weight * (((m == n) ? 1.0 : 0.0) - 1.0 / double(nen));
            if (unsteady)
            {
                Ae[m][n] = alpha * dt * value;
                be[m] -= (1.0 - alpha) * dt * value * this->nodeTemperature[element.getNodeId(n)];
            }
            else
            {
                Ae[m][n] = value;
            }
        }
    }
}

void RSolverFluidHeat::computeElementGeneral(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidHeatMatrixContainer> &matrixManager)
{
    const RElement &element = this->pModel->getElement(elementID);
    uint nen = element.size();
    uint nInp = RElement::getNIntegrationPoints(element.getType());

    double ca = this->elementDensity[elementID] * this->elementCapacity[elementID];
    double k = this->elementConduction[elementID];

    FluidHeatMatrixContainer &matrixContainer = matrixManager.getMatricies(element.getType());
    matrixContainer.clear();

    RRVector &sv = matrixContainer.sv;

    for (uint intPoint=0;intPoint<nInp;intPoint++)
    {
        const RElementShapeFunction &shapeFunc = RElement::getShapeFunction(element.getType(),intPoint);
        const RRVector &N = shapeFunc.getN();
        const RRMatrix &B = this->shapeDerivations[elementID]->getDerivative(intPoint);
        double integValue = std::fabs(this->shapeDerivations[elementID]->getJacobian(intPoint)) * shapeFunc.getW();

        // Velocity and heat source at integration point
        RR3Vector v(0.0,0.0,0.0);
        double q = 0.0;
        for (uint n=0;n<nen;n++)
        {
            uint nodeID = element.getNodeId(n);
            v[0] += N[n] * this->nodeVelocity.x[nodeID];
            v[1] += N[n] * this->nodeVelocity.y[nodeID];
            v[2] += N[n] * this->nodeVelocity.z[nodeID];
            q += N[n] * this->nodeHeat[nodeID];
        }
        for (uint n=0;n<nen;n++)
        {
            sv[n] = v[0] * B[n][0] + v[1] * B[n][1] + v[2] * B[n][2];
        }
        double tau = this->findStabilization(elementID,sv,v.length());

        for (uint m=0;m<nen;m++)
        {
            for (uint n=0;n<nen;n++)
            {
                matrixContainer.me[m][n] += integValue * ca * N[m] * N[n];
                matrixContainer.ce[m][n] += integValue * ca * (N[m] + tau * sv[m]) * sv[n];
                matrixContainer.ke[m][n] += integValue * k * (B[m][0] * B[n][0] + B[m][1] * B[n][1] + B[m][2] * B[n][2]);
            }
            matrixContainer.fv[m] += integValue * (N[m] * this->nodeHeat[element.getNodeId(m)] + tau * sv[m] * q);
        }
    }

    this->combineElementTerms(matrixContainer,Ae,be,element);
}

void RSolverFluidHeat::computeElementConstantDerivative(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidHeatMatrixContainer> &matrixManager)
{
    const RElement &element = this->pModel->getElement(elementID);
    uint nen = element.size();

    double ca = this->elementDensity[elementID] * this->elementCapacity[elementID];
    double k = this->elementConduction[elementID];

    FluidHeatMatrixContainer &matrixContainer = matrixManager.getMatricies(element.getType());
    matrixContainer.clear();

    const RRVector &iN = RElement::getMassVector(element.getType());
    const RRMatrix &iNiN = RElement::getMassMatrix(element.getType());
    double wt = RElement::getTotalWeightFactor(element.getType());
    const RRMatrix &B = this->shapeDerivations[elementID]->getDerivative(0);
    double detJ = std::fabs(this->shapeDerivations[elementID]->getJacobian(0));

    // Mean velocity and heat source of the element
    RR3Vector ve(0.0,0.0,0.0);
    double q = 0.0;
    for (uint n=0;n<nen;n++)
    {
        uint nodeID = element.getNodeId(n);
        ve[0] += this->nodeVelocity.x[nodeID] / double(nen);
        ve[1] += this->nodeVelocity.y[nodeID] / double(nen);
        ve[2] += this->nodeVelocity.z[nodeID] / double(nen);
        q += this->nodeHeat[nodeID] / double(nen);
    }
    RRVector &sv = matrixContainer.sv;
    for (uint n=0;n<nen;n++)
    {
        sv[n] = ve[0] * B[n][0] + ve[1] * B[n][1] + ve[2] * B[n][2];
    }
    double tau = this->findStabilization(elementID,sv,ve.length());

    for (uint m=0;m<nen;m++)
    {
        // Integral of velocity weighted with shape function of node m
        RR3Vector v(0.0,0.0,0.0);
        for (uint o=0;o<nen;o++)
        {
            uint nodeID = element.getNodeId(o);
            v[0] += iNiN[m][o] * this->nodeVelocity.x[nodeID];
            v[1] += iNiN[m][o] * this->nodeVelocity.y[nodeID];
            v[2] += iNiN[m][o] * this->nodeVelocity.z[nodeID];
        }
        for (uint n=0;n<nen;n++)
        {
            matrixContainer.me[m][n] = detJ * ca * iNiN[m][n];
            matrixContainer.ce[m][n] = detJ * ca * (v[0] * B[n][0] + v[1] * B[n][1] + v[2] * B[n][2] + wt * tau * sv[m] * sv[n]);
            matrixContainer.ke[m][n] = detJ * k * wt * (B[m][0] * B[n][0] + B[m][1] * B[n][1] + B[m][2] * B[n][2]);
        }
        matrixContainer.fv[m] = detJ * (iN[m] * this->nodeHeat[element.getNodeId(m)] + wt * tau * sv[m] * q);
    }

    this->combineElementTerms(matrixContainer,Ae,be,element);
}

void RSolverFluidHeat::combineElementTerms(FluidHeatMatrixContainer &matrixContainer, RRMatrix &Ae, RRVector &be, const RElement &element) const
{
    uint nen = element.size();

    RRMatrix &me = matrixContainer.me;
    RRMatrix &ce = matrixContainer.ce;
    const RRMatrix &ke = matrixContainer.ke;
    const RRVector &fv = matrixContainer.fv;

    if (!this->pModel->getTimeSolver().getEnabled())
    {
        for (uint m=0;m<nen;m++)
        {
            for (uint n=0;n<nen;n++)
            {
                Ae[m][n] = ce[m][n] + ke[m][n];
            }
            be[m] = fv[m];
        }
        return;
    }

    // Stabilized advection is accurate at walls, but it can overshoot, and where the computed velocity is
    // not exactly divergence free, such errors can grow with time. Nodes which are hotter or colder than all
    // of their neighbours are therefore connected to them by artificial conduction, as small as needed to
    // remove positive off-diagonal terms, and their heat capacity is lumped. This pulls them back towards
    // their neighbours. It is not used everywhere, since it would multiply the heat transfer at walls.
    // Nodes with prescribed temperature are never marked.
    for (uint m=0;m<nen;m++)
    {
        for (uint n=m+1;n<nen;n++)
        {
            if (!this->extremeNodes[element.getNodeId(m)] && !this->extremeNodes[element.getNodeId(n)])
            {
                continue;
            }
            double d = std::max(0.0,std::max(ce[m][n] + ke[m][n],ce[n][m] + ke[n][m]));
            ce[m][n] -= d;
            ce[n][m] -= d;
            ce[m][m] += d;
            ce[n][n] += d;

            double mass = me[m][n];
            me[m][n] -= mass;
            me[n][m] -= mass;
            me[m][m] += mass;
            me[n][n] += mass;
        }
    }

    double alpha = this->pModel->getTimeSolver().getTimeMarchApproximationCoefficient();
    double dt = this->pModel->getTimeSolver().getCurrentTimeStepSize();

    for (uint m=0;m<nen;m++)
    {
        be[m] = dt * fv[m];
        for (uint n=0;n<nen;n++)
        {
            double rate = ce[m][n] + ke[m][n];
            Ae[m][n] = me[m][n] + alpha * dt * rate;
            be[m] += (me[m][n] - (1.0 - alpha) * dt * rate) * this->nodeTemperature[element.getNodeId(n)];
        }
    }
}

void RSolverFluidHeat::assemblyMatrix(unsigned int elementID, const RRMatrix &Ae, const RRVector &be)
{
    const RElement &rElement = this->pModel->getElement(elementID);
    RRVector fe(be);

    // Apply explicit boundary conditions.
    for (uint m=0;m<rElement.size();m++)
    {
        uint mp = 0;
        if (!this->nodeBook.getValue(rElement.getNodeId(m),mp))
        {
            for (uint n=0;n<rElement.size();n++)
            {
                fe[n] -= Ae[n][m] * this->nodeTemperature[rElement.getNodeId(m)];
            }
        }
    }

    // Assembly final matrix system
    for (uint m=0;m<rElement.size();m++)
    {
        uint mp = 0;

        if (this->nodeBook.getValue(rElement.getNodeId(m),mp))
        {
            this->b[mp] += fe[m];

            for (uint n=0;n<rElement.size();n++)
            {
                uint np = 0;

                if (this->nodeBook.getValue(rElement.getNodeId(n),np))
                {
                    this->A.addValue(mp,np,Ae[m][n]);
                }
            }
        }
    }
}

void RSolverFluidHeat::assemblyMatrix(unsigned int elementID, const RRMatrix &Ae, const RRVector &be, RSparseMatrix &Ap, RRVector &bp)
{
    const RElement &rElement = this->pModel->getElement(elementID);
    RRVector fe(be);

    // Apply explicit boundary conditions.
    for (uint m=0;m<rElement.size();m++)
    {
        uint mp = 0;
        uint nodeID = rElement.getNodeId(m);
        if (!this->nodeBook.getValue(nodeID,mp))
        {
            for (uint n=0;n<rElement.size();n++)
            {
                fe[n] -= Ae[n][m] * this->nodeTemperature[nodeID];
            }
        }
    }

    // Assembly final matrix system
    for (uint m=0;m<rElement.size();m++)
    {
        uint mp = 0;
        uint nodeIDm = rElement.getNodeId(m);

        if (this->nodeBook.getValue(nodeIDm,mp))
        {
            bp[mp] += fe[m];

            for (uint n=0;n<rElement.size();n++)
            {
                uint np = 0;
                uint nodeIDn = rElement.getNodeId(n);

                if (this->nodeBook.getValue(nodeIDn,np))
                {
                    Ap.addValue(mp,np,Ae[m][n]);
                }
            }
        }
    }
}
