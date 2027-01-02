#include <algorithm>
#include <map>
#include <array>
#include <atomic>
#include <cmath>
#include <omp.h>

#include "rsolverfluid.h"
#include "rmatrixsolver.h"
#include "rwalldistance.h"

static const double inv6 = 1.0 / 6.0;

class FluidMatrixContainer
{
    public:

        bool initialized;

        // Element level matricies
        RRMatrix me;    // m
        RRMatrix ce;    // c
        RRMatrix ke;    // k
        RRMatrix ge;    // g
        RRMatrix geT;   // gT
        RRMatrix cpe;   // c+
        RRMatrix cte;   // c~
        RRMatrix ctpe;  // c~+
        RRMatrix kte;   // k~
        RRMatrix ktpe;  // k~+
        RRMatrix ktppe; // k~++
        RRMatrix yte;   // y~
        RRMatrix bte;   // B
        RRMatrix ye;    // y
        RRMatrix ype;   // y+
        RRMatrix the;   // 0
        RRMatrix epe;   // e

        // Element level vectors
        RRVector fv;    // f
        RRVector ftv;   // f~
        RRVector etv;   // e~
        RRVector mv;    // m
        RRVector cv;    // c
        RRVector kv;    // k
        RRVector gv;    // g
        RRVector gvT;   // gT
        RRVector ctv;   // c~
        RRVector ktv;   // k~
        RRVector ytv;   // y~
        RRVector btv;   // B
        RRVector yv;    // y
        RRVector thv;   // 0
        RRVector ev;    // e

        // Element level equations
        RRMatrix Ae11;
        RRMatrix Ae12;
        RRMatrix Ae21;
        RRMatrix Ae22;
        RRVector be1;
        RRVector be2;

        // Assembled element system (thread-local, avoids per-element heap allocation)
        RRMatrix Ae;
        RRVector be;

        // Thread-local temporary vectors (avoid per-element allocation)
        RRVector ax;
        RRVector ay;
        RRVector az;
        RRVector vdiv;

    public:

        FluidMatrixContainer() : initialized(false)
        {

        }

        void resize(uint nen)
        {
            this->me.resize(nen*3,nen*3,0.0);
            this->ce.resize(nen*3,nen*3,0.0);
            this->ke.resize(nen*3,nen*3,0.0);
            this->ge.resize(nen*3,nen,0.0);
            this->geT.resize(nen,nen*3,0.0);
            this->cpe.resize(nen*3,nen*3,0.0);
            this->cte.resize(nen*3,nen*3,0.0);
            this->ctpe.resize(nen*3,nen*3,0.0);
            this->kte.resize(nen*3,nen*3,0.0);
            this->ktpe.resize(nen*3,nen*3,0.0);
            this->ktppe.resize(nen*3,nen*3,0.0);
            this->yte.resize(nen*3,nen,0.0);
            this->bte.resize(nen,nen*3,0.0);
            this->ye.resize(nen,nen*3,0.0);
            this->ype.resize(nen,nen*3,0.0);
            this->the.resize(nen,nen,0.0);
            this->epe.resize(nen*3,nen*3,0.0);

            this->fv.resize(nen*3,0.0);
            this->ftv.resize(nen*3,0.0);
            this->etv.resize(nen,0.0);
            this->mv.resize(nen*3,0.0);
            this->cv.resize(nen*3,0.0);
            this->kv.resize(nen*3,0.0);
            this->gv.resize(nen*3,0.0);
            this->gvT.resize(nen,0.0);
            this->ctv.resize(nen*3,0.0);
            this->ktv.resize(nen*3,0.0);
            this->ytv.resize(nen*3,0.0);
            this->btv.resize(nen,0.0);
            this->yv.resize(nen,0.0);
            this->thv.resize(nen,0.0);
            this->ev.resize(nen*3,0.0);

            this->Ae11.resize(nen*3,nen*3,0.0);
            this->Ae12.resize(nen*3,nen,0.0);
            this->Ae21.resize(nen,nen*3,0.0);
            this->Ae22.resize(nen,nen,0.0);
            this->be1.resize(nen*3,0.0);
            this->be2.resize(nen,0.0);

            this->Ae.resize(nen*4,nen*4,0.0);
            this->be.resize(nen*4,0.0);

            // Thread-local temporary vectors
            this->ax.resize(nen,0.0);
            this->ay.resize(nen,0.0);
            this->az.resize(nen,0.0);
            this->vdiv.resize(nen,0.0);

            this->initialized = true;
        }

        void clear()
        {
            this->me.fill(0.0);
            this->ce.fill(0.0);
            this->ke.fill(0.0);
            this->ge.fill(0.0);
            this->geT.fill(0.0);
            this->cpe.fill(0.0);
            this->cte.fill(0.0);
            this->ctpe.fill(0.0);
            this->kte.fill(0.0);
            this->ktpe.fill(0.0);
            this->ktppe.fill(0.0);
            this->yte.fill(0.0);
            this->bte.fill(0.0);
            this->ye.fill(0.0);
            this->ype.fill(0.0);
            this->the.fill(0.0);
            this->epe.fill(0.0);

            this->fv.fill(0.0);
            this->ftv.fill(0.0);
            this->etv.fill(0.0);
            this->mv.fill(0.0);
            this->cv.fill(0.0);
            this->kv.fill(0.0);
            this->gv.fill(0.0);
            this->gvT.fill(0.0);
            this->ctv.fill(0.0);
            this->ktv.fill(0.0);
            this->ytv.fill(0.0);
            this->btv.fill(0.0);
            this->yv.fill(0.0);
            this->thv.fill(0.0);
            this->ev.fill(0.0);

            this->Ae11.fill(0.0);
            this->Ae12.fill(0.0);
            this->Ae21.fill(0.0);
            this->Ae22.fill(0.0);
            this->be1.fill(0.0);
            this->be2.fill(0.0);

            this->Ae.fill(0.0);
            this->be.fill(0.0);

            // Thread-local temporary vectors
            this->ax.fill(0.0);
            this->ay.fill(0.0);
            this->az.fill(0.0);
            this->vdiv.fill(0.0);
        }
};

bool RSolverFluid::verifyJacobianRequested = false;

const double RSolverFluid::residualDropRatio = 0.1;
const double RSolverFluid::maxFlowDifference = 0.05;
//! Flow in a pipe stays laminar below this Reynolds number.
static const double criticalReynoldsNumber = 2300.0;
// Step of the central difference used by verifyJacobian(). Around the cube root
// of the machine epsilon, which balances the truncation of the difference
// against the cancellation in it. At 1.0e-7 the pressure block of a model at
// rest read 2.5 per cent out, which was the difference and not the matrix.
const double RSolverFluid::differenceStep = 1.0e-5;

const double RSolverFluid::pseudoCourantNumber = 5.0;

const double RSolverFluid::maxInterfaceChange = 1.0e-3;

const double RSolverFluid::maxInterfaceStepRatio = 0.3;
const double RSolverFluid::maxCapillaryStepRatio = 5.0;

const double RSolverFluid::minRelaxation = 0.1;
const double RSolverFluid::relaxationCutFactor = 0.5;
const double RSolverFluid::relaxationGrowFactor = 1.25;
const double RSolverFluid::relaxationRiseTolerance = 0.02;

//! Coefficient of the zero-equation turbulence model of Chen and Xu (1998).
static const double zeroEquationCoefficient = 0.03874;
//! Share by which turbulent viscosity follows the velocity field in one pass.
static const double turbulentViscosityRelaxation = 0.5;
//! Constants of the law of the wall for smooth walls.
static const double wallLawKappa = 0.41;
static const double wallLawB = 5.0;

RSolverFluid::RSolverFluid(RModel *pModel, const QString &modelFileName, const QString &convergenceFileName, RSolverSharedData &sharedData)
    : RSolverGeneric(pModel,modelFileName,convergenceFileName,sharedData)
    , streamVelocity(1.0)
    , turbulent(false)
    , cvgV(0.0)
    , cvgP(0.0)
    , statsCounter(0)
    , statsOldResidual(0.0)
    , residual(0.0)
    , residualFirst(0.0)
    , previousResidual(0.0)
    , residualMax(0.0)
    , pseudoTimeDamping(0.0)
    , relaxation(1.0)
    , interfaceTimeStep(RConstants::eod)
    , fluidVolume{0.0,0.0}
    , longInterfaceStepReported(false)
    , jacobianVerified(false)
    , freezeStabilization(false)
    , lostFlowReported(false)
    , highReynoldsNumberReported(false)
    , xInitialized(false)
{
    this->problemType = R_PROBLEM_FLUID;
    this->nodeAcceleration.x.resize(this->pModel->getNNodes(),0.0);
    this->nodeAcceleration.y.resize(this->pModel->getNNodes(),0.0);
    this->nodeAcceleration.z.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocity.x.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocity.y.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocity.z.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocityOld.x.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocityOld.y.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocityOld.z.resize(this->pModel->getNNodes(),0.0);
    this->nodePressure.resize(this->pModel->getNNodes(),0.0);
}

RSolverFluid::~RSolverFluid()
{
    this->clearShapeDerivatives();
}

bool RSolverFluid::hasConverged() const
{
    // A task group with no convergence value runs all of its iterations.
    if (this->taskCvgValue <= 0.0)
    {
        return false;
    }

    // Always take a second pass, so that a field which has not moved yet - a
    // model with no inflow, or the very first assembly - is not mistaken for a
    // converged one.
    if (this->taskIteration < 1)
    {
        return false;
    }

    if (this->cvgV >= this->taskCvgValue || this->cvgP >= this->taskCvgValue)
    {
        return false;
    }

    if (this->usesKEpsilonModel() &&
        (this->kEpsilonModel.getEnergyConvergence() >= this->taskCvgValue ||
         this->kEpsilonModel.getDissipationConvergence() >= this->taskCvgValue))
    {
        return false;
    }

    if (this->tracksInterface() && this->interfaceModel.getConvergence() >= RSolverFluid::maxInterfaceChange)
    {
        return false;
    }

    // A small increment on its own is not a solution. A nearly singular system -
    // a model with no pressure reference, or a mesh which can not carry the
    // Reynolds number asked of it - takes tiny steps while its residual stays
    // where it was, or climbs. The residual has to have come down as well.
    if (this->residualFirst > RConstants::eps)
    {
        return (this->residual <= this->residualFirst * RSolverFluid::residualDropRatio);
    }

    // The solve started at a residual of zero - it can only stay there.
    return (this->residual <= RConstants::eps);
}

double RSolverFluid::findReynoldsNumber()
{
    const uint velocityPosition = this->pModel->findVariable(R_VARIABLE_VELOCITY);
    if (velocityPosition == RConstants::eod)
    {
        return 0.0;
    }
    const RVariable &velocity = this->pModel->getVariable(velocityPosition);
    const uint ne = this->pModel->getNElements();
    if (this->elementDensity.size() != ne || this->elementViscosity.size() != ne)
    {
        return 0.0;
    }

    // Laminar flow does not need the distance elsewhere, it is found once for a mesh.
    if (this->nodeWallDistance.size() != this->pModel->getNNodes() && !this->computeWallDistance())
    {
        return 0.0;
    }

    // Material properties are kept in units of the solver.
    const double scale = this->scales.findScaleFactor(RMaterialProperty::DynamicViscosity) / this->scales.findScaleFactor(RMaterialProperty::Density);

    double reynoldsNumber = 0.0;
    for (uint i=0;i<ne;i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (!this->computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()) || !(this->elementViscosity[i] > 0.0))
        {
            continue;
        }
        for (uint j=0;j<rElement.size();j++)
        {
            const uint nodeID = rElement.getNodeId(j);
            const double speed = RR3Vector(velocity.getValue(0,nodeID),velocity.getValue(1,nodeID),velocity.getValue(2,nodeID)).length();
            reynoldsNumber = std::max(reynoldsNumber,scale * this->elementDensity[i] * speed * this->nodeWallDistance[nodeID] / this->elementViscosity[i]);
        }
    }
    return reynoldsNumber;
}

void RSolverFluid::checkReynoldsNumber()
{
    if (this->turbulent || this->highReynoldsNumberReported)
    {
        return;
    }
    const double reynoldsNumber = this->findReynoldsNumber();
    if (reynoldsNumber > criticalReynoldsNumber)
    {
        // Two digits are as many as the estimate is worth.
        const double precision = std::pow(10.0,std::floor(std::log10(reynoldsNumber)) - 1.0);
        RLogger::warning("Flow is computed as laminar, but its Reynolds number is about %.0f and above %.0f flow is usually turbulent. "
                         "Results can be wrong, consider a turbulence model in the fluid flow setup.\n",
                         std::round(reynoldsNumber/precision)*precision,criticalReynoldsNumber);
        // In a transient analysis it is reported once, not in every time step.
        this->highReynoldsNumberReported = true;
    }
}

void RSolverFluid::finishTask()
{
    this->checkReynoldsNumber();

    if (this->tracksInterface())
    {
        RLogger::info("Denser fluid:  % -13g [m^3]\n",this->fluidVolume[0]);
        RLogger::info("Lighter fluid: % -13g [m^3]\n",this->fluidVolume[1]);
    }

    // Without an opening there is no flow to compare. Slip along curved walls
    // alone would leave small and unequal flow rates.
    bool open = false;
    for (uint i=0;i<this->pModel->getNSurfaces() && !open;i++)
    {
        const RSurface &rSurface = this->pModel->getSurface(i);
        open = rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_INFLOW_VELOCITY) ||
               rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_INFLOW_VOLURATE) ||
               rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT) ||
               rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_PRESSURE_IMPLICIT);
    }
    if (!open)
    {
        return;
    }

    double inflow = 0.0;
    double outflow = 0.0;
    RSolverFluid::findFlowRates(*this->pModel,this->computableElements,inflow,outflow);

    RLogger::info("Inflow:        % -13g [m^3/s]\n",inflow);
    RLogger::info("Outflow:       % -13g [m^3/s]\n",outflow);

    const double larger = std::max(inflow,outflow);
    if (larger == 0.0)
    {
        return;
    }

    // Written so that a result which is not a number is reported as well.
    const double difference = std::fabs(inflow - outflow) / larger;
    const bool balanced = (difference <= RSolverFluid::maxFlowDifference);
    // In a transient analysis it is reported once, not in every time step.
    if (!balanced && !this->lostFlowReported)
    {
        RLogger::warning("Inflow %g m^3/s and outflow %g m^3/s differ by %.1f %%. "
                         "Results are not reliable, even if the solver has converged. "
                         "Increase the number of inner iterations of the GMRES matrix solver "
                         "or refine the mesh at inflows and outflows.\n",
                         inflow,outflow,100.0*difference);
    }
    this->lostFlowReported = !balanced;
}

void RSolverFluid::findFlowRates(const RModel &rModel, const RBVector &elements, double &inflow, double &outflow)
{
    inflow = 0.0;
    outflow = 0.0;

    const uint velocityPosition = rModel.findVariable(R_VARIABLE_VELOCITY);
    if (velocityPosition == RConstants::eod)
    {
        return;
    }
    const RVariable &velocity = rModel.getVariable(velocityPosition);

    // Corner nodes of a face, the last one of a triangle is RConstants::eod.
    struct Face
    {
        std::array<uint,4> nodes;
        std::array<uint,4> key;
        uint elementID;
    };
    static const std::vector<std::array<uint,4>> tetrahedronFaces =
    {
        {0,1,2,RConstants::eod}, {0,1,3,RConstants::eod}, {0,2,3,RConstants::eod}, {1,2,3,RConstants::eod}
    };
    static const std::vector<std::array<uint,4>> hexahedronFaces =
    {
        {0,1,2,3}, {4,5,6,7}, {0,1,5,4}, {1,2,6,5}, {2,3,7,6}, {3,0,4,7}
    };

    std::vector<Face> faces;
    for (uint i=0;i<rModel.getNElements();i++)
    {
        if (!elements[i])
        {
            continue;
        }
        const RElement &rElement = rModel.getElement(i);
        const bool tetrahedron = (rElement.getType() == R_ELEMENT_TETRA1 || rElement.getType() == R_ELEMENT_TETRA2);
        if (!tetrahedron && rElement.getType() != R_ELEMENT_HEXA1)
        {
            continue;
        }
        for (const std::array<uint,4> &corners : (tetrahedron ? tetrahedronFaces : hexahedronFaces))
        {
            Face face;
            face.elementID = i;
            for (uint j=0;j<4;j++)
            {
                face.nodes[j] = (corners[j] == RConstants::eod) ? RConstants::eod : rElement.getNodeId(corners[j]);
            }
            face.key = face.nodes;
            std::sort(face.key.begin(),face.key.end());
            faces.push_back(face);
        }
    }
    std::sort(faces.begin(),faces.end(),[](const Face &a, const Face &b) { return a.key < b.key; });

    for (size_t i=0;i<faces.size();i++)
    {
        // A face between two elements is not on the boundary.
        if ((i > 0 && faces[i-1].key == faces[i].key) || (i+1 < faces.size() && faces[i+1].key == faces[i].key))
        {
            continue;
        }

        const RElement &rElement = rModel.getElement(faces[i].elementID);
        const uint nCorners = (rElement.getType() == R_ELEMENT_HEXA1) ? 8 : 4;
        RR3Vector center(0.0,0.0,0.0);
        for (uint j=0;j<nCorners;j++)
        {
            const RNode &rNode = rModel.getNode(rElement.getNodeId(j));
            center[0] += rNode.getX()/double(nCorners);
            center[1] += rNode.getY()/double(nCorners);
            center[2] += rNode.getZ()/double(nCorners);
        }

        double flowRate = 0.0;
        const uint nTriangles = (faces[i].nodes[3] == RConstants::eod) ? 1 : 2;
        for (uint j=0;j<nTriangles;j++)
        {
            const uint ids[3] = { faces[i].nodes[0], faces[i].nodes[j+1], faces[i].nodes[j+2] };
            const RNode &n0 = rModel.getNode(ids[0]);
            const RNode &n1 = rModel.getNode(ids[1]);
            const RNode &n2 = rModel.getNode(ids[2]);
            const double a[3] = { n1.getX()-n0.getX(), n1.getY()-n0.getY(), n1.getZ()-n0.getZ() };
            const double b[3] = { n2.getX()-n0.getX(), n2.getY()-n0.getY(), n2.getZ()-n0.getZ() };
            // Normal as long as the area, pointing out of the element
            double normal[3] = { 0.5*(a[1]*b[2] - a[2]*b[1]), 0.5*(a[2]*b[0] - a[0]*b[2]), 0.5*(a[0]*b[1] - a[1]*b[0]) };
            const double side = normal[0]*(n0.getX()-center[0]) + normal[1]*(n0.getY()-center[1]) + normal[2]*(n0.getZ()-center[2]);
            for (uint k=0;k<3;k++)
            {
                const double meanVelocity = (velocity.getValue(k,ids[0]) + velocity.getValue(k,ids[1]) + velocity.getValue(k,ids[2]))/3.0;
                flowRate += ((side < 0.0) ? -normal[k] : normal[k])*meanVelocity;
            }
        }
        // Not a number ends up in the outflow.
        if (flowRate < 0.0)
        {
            inflow -= flowRate;
        }
        else
        {
            outflow += flowRate;
        }
    }
}

void RSolverFluid::initialize()
{
    if (!this->xInitialized)
    {
        this->nodeVelocity.x.resize(this->pModel->getNNodes(),0.0);
        this->nodeVelocity.y.resize(this->pModel->getNNodes(),0.0);
        this->nodeVelocity.z.resize(this->pModel->getNNodes(),0.0);
        this->elementVelocity.x.resize(this->pModel->getNElements(),0.0);
        this->elementVelocity.y.resize(this->pModel->getNElements(),0.0);
        this->elementVelocity.z.resize(this->pModel->getNElements(),0.0);
        this->nodeAcceleration.x.resize(this->pModel->getNNodes(),0.0);
        this->nodeAcceleration.y.resize(this->pModel->getNNodes(),0.0);
        this->nodeAcceleration.z.resize(this->pModel->getNNodes(),0.0);
        this->nodeVelocityOld.x.resize(this->pModel->getNNodes(),0.0);
        this->nodeVelocityOld.y.resize(this->pModel->getNNodes(),0.0);
        this->nodeVelocityOld.z.resize(this->pModel->getNNodes(),0.0);
        this->elementPressure.resize(this->pModel->getNElements(),0.0);
        this->xInitialized = true;
    }
}

void RSolverFluid::updateScales()
{
    RRVector eRo;
    RRVector eU;

    this->generateMaterialVecor(RMaterialProperty::Density,eRo);
    this->generateMaterialVecor(RMaterialProperty::DynamicViscosity,eU);

    // Units follow the densest fluid. An average would depend on how many elements
    // each of the fluids has.
    this->referenceDensity = 0.0;
    this->referenceViscosity = 0.0;
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        if (eU[i] != 0.0 && eRo[i] > this->referenceDensity)
        {
            this->referenceDensity = eRo[i];
            this->referenceViscosity = eU[i];
        }
    }

    this->scales.setMetre(this->findMeshScale());

    this->turbulent = false;
    if (this->pModel->getProblemSetup().getFluidSetup().getTurbulenceModel() != R_TURBULENCE_MODEL_NONE)
    {
        for (uint i=0;i<this->pModel->getNElementGroups() && !this->turbulent;i++)
        {
            const RElementGroup *pElementGroup = this->pModel->getElementGroupPtr(i);
            this->turbulent = (pElementGroup && pElementGroup->size() > 0 && pElementGroup->hasBoundaryCondition(R_BOUNDARY_CONDITION_WALL));
        }
        if (!this->turbulent)
        {
            RLogger::warning("Turbulence model needs a wall, but the model has none - flow is computed as laminar.\n");
        }
    }

    if (this->turbulent)
    {
        // Units are chosen to make velocity and viscosity one. With laminar
        // viscosity the density is of the order of the Reynolds number then, and
        // the mass balance is lost in the matrix solver next to the momentum
        // balance. Viscosity typical for the turbulent flow keeps the two
        // comparable.
        const double v = RSolverFluid::computeStreamVelocity(*this->pModel,this->nodeVelocity,false);
        const double l = 1.0 / this->scales.getMetre();
        const double u = this->referenceViscosity + 0.1 * zeroEquationCoefficient * this->referenceDensity * v * l;

        if (u > 0.0)
        {
            this->scales.setSecond(v / l);
            this->scales.setKilogram(v / (u * l * l));
            return;
        }
    }

    this->scales.setSecond(this->findTimeScale());
    this->scales.setKilogram(this->findWeightScale());
}

void RSolverFluid::recover()
{
    this->recoveryStopWatch.reset();
    this->recoveryStopWatch.resume();

    this->recoverVariable(R_VARIABLE_VELOCITY,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),0,this->nodeVelocity.x,0.0);
    this->recoverVariable(R_VARIABLE_VELOCITY,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),1,this->nodeVelocity.y,0.0);
    this->recoverVariable(R_VARIABLE_VELOCITY,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),2,this->nodeVelocity.z,0.0);
//    this->recoverVariable(R_VARIABLE_ACCELERATION,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),0,this->nodeAcceleration.x);
//    this->recoverVariable(R_VARIABLE_ACCELERATION,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),1,this->nodeAcceleration.y);
//    this->recoverVariable(R_VARIABLE_ACCELERATION,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),2,this->nodeAcceleration.z);
    this->recoverVariable(R_VARIABLE_PRESSURE,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),0,this->nodePressure,0.0);
    if (this->usesKEpsilonModel())
    {
        this->recoverVariable(R_VARIABLE_TURBULENT_KINETIC_ENERGY,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),0,this->kEpsilonModel.getNodeEnergy(),0.0);
        this->recoverVariable(R_VARIABLE_TURBULENT_DISSIPATION_RATE,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),0,this->kEpsilonModel.getNodeDissipation(),0.0);
    }

    this->recoveryStopWatch.pause();
}

void RSolverFluid::prepare()
{
    RLogger::info("Building matrix system\n");
    RLogger::indent();

    this->buildStopWatch.reset();

    if (this->taskIteration == 0 || this->meshChanged)
    {
        this->generateNodeBook();
        this->findInputVectors();
    }

    // Density and viscosity follow the temperature left in the shared data by
    // a heat transfer task. They are evaluated on every pass, not only on the
    // first pass of a solve, so that in a task loop alternating flow and heat
    // transfer the flow sees the temperature of the latest heat transfer pass.
    // That is what lets a steady-state run couple the two - a temperature
    // dependent density turns the body force rho*g into a buoyancy force.
    this->generateMaterialVecor(RMaterialProperty::Density,this->elementDensity);
    this->generateMaterialVecor(RMaterialProperty::DynamicViscosity,this->elementViscosity);

    {
        const uint ne = this->pModel->getNElements();
        this->elementPressure.resize(ne,0.0);
        this->elementVelocity.x.resize(ne,0.0);
        this->elementVelocity.y.resize(ne,0.0);
        this->elementVelocity.z.resize(ne,0.0);
        #pragma omp parallel for default(shared)
        for (int64_t i=0;i<int64_t(ne);i++)
        {
            const RElement &el = this->pModel->getElement(uint(i));
            uint nen = el.size();
            double p = 0.0, vx = 0.0, vy = 0.0, vz = 0.0;
            for (uint j=0;j<nen;j++)
            {
                uint nid = el.getNodeId(j);
                p  += this->nodePressure[nid];
                vx += this->nodeVelocity.x[nid];
                vy += this->nodeVelocity.y[nid];
                vz += this->nodeVelocity.z[nid];
            }
            double inv = 1.0 / double(nen);
            this->elementPressure[uint(i)]    = p  * inv;
            this->elementVelocity.x[uint(i)] = vx * inv;
            this->elementVelocity.y[uint(i)] = vy * inv;
            this->elementVelocity.z[uint(i)] = vz * inv;
        }
    }

    if (this->meshChanged)
    {
        this->computeElementScales();
        // Node positions changed - cached derivatives are stale.
        this->clearShapeDerivatives();
        this->computeShapeDerivatives();
        if (this->turbulent)
        {
            if (!this->computeWallDistance())
            {
                RLogger::warning("No wall touches the fluid - flow is computed as laminar.\n");
                this->turbulent = false;
            }
            this->kEpsilonModel.meshChanged();
        }
        else
        {
            // Found again when it is needed.
            this->nodeWallDistance.clear();
        }
    }
    if (this->taskIteration == 0)
    {
        this->computeFreePressureNodeHeight();
        this->streamVelocity = RSolverFluid::computeStreamVelocity(*this->pModel,this->nodeVelocity,false);
    }
    if (this->tracksInterface())
    {
        if (!this->freezeStabilization)
        {
            this->moveInterface();
        }
        this->mixFluids();
        this->computeDensityHead();
    }
    // Held while the Jacobian check perturbs the field, as the stabilisation
    // parameters are - the matrix carries no derivative of it.
    if (!this->freezeStabilization)
    {
        this->computeTurbulentViscosity();
    }

    RRVector elementFreePressure;
    RBVector elementFreePressureSetValues;
    this->computeElementFreePressure(elementFreePressure,elementFreePressureSetValues);

    if (this->taskIteration == 0 || this->meshChanged)
    {
        this->buildSparseMatrixPattern(elementFreePressureSetValues);
    }
    this->A.fillValues(0.0);
    this->b.resize(this->nodeBook.getNEnabled());
    this->b.fill(0.0);
    this->x.resize(this->nodeBook.getNEnabled());
    this->x.fill(0.0);

    int np = omp_get_max_threads();

    // Per-thread assembly buffers are members - copying the matrix pattern
    // into them is only needed when the pattern itself was rebuilt.
    std::vector<RSparseMatrix> &Ap = this->threadAssemblyMatrices;
    std::vector<RRVector> &bp = this->threadAssemblyVectors;

    if (this->taskIteration == 0 || this->meshChanged || int(Ap.size()) != np)
    {
        Ap.resize(np);
        bp.resize(np);
        for (int i=0;i<np;i++)
        {
            Ap[i] = this->A;
            bp[i].resize(this->nodeBook.getNEnabled());
        }
    }
    for (int i=0;i<np;i++)
    {
        Ap[i].fillValues(0.0);
        bp[i].fill(0.0);
    }

    this->pseudoTimeDamping = this->findPseudoTimeDamping();

    std::atomic<bool> abort{false};

    RMatrixManager<FluidMatrixContainer> matrixManager;

    if (this->meshChanged)
    {
        this->elementNormals.resize(this->pModel->getNElements(),RR3Vector(0.0,0.0,0.0));
        this->elementGravityMagnitude.resize(this->pModel->getNElements());
    }

    this->buildStopWatch.resume();

    // Compute element matrices
    #pragma omp parallel for default(shared) private(matrixManager)
    for (int64_t i=0;i<int64_t(this->pModel->getNElements());i++)
    {
        uint elementID = uint(i);

        const RElement &element = this->pModel->getElement(elementID);

        if (abort.load(std::memory_order_relaxed))
        {
            continue;
        }
        try
        {
            uint nInp = RElement::getNIntegrationPoints(element.getType());

            FluidMatrixContainer &mc = matrixManager.getMatricies(element.getType());
            mc.Ae.fill(0.0);
            mc.be.fill(0.0);
            RRMatrix &Ae = mc.Ae;
            RRVector &be = mc.be;

            if (R_ELEMENT_TYPE_IS_SURFACE(element.getType()))
            {
                if (!elementFreePressureSetValues[elementID])
                {
                    continue;
                }

                RR3Vector &normal = this->elementNormals[elementID];
                if (this->meshChanged)
                {
                    // no need to recalculate if mesh does not change !!!
                    element.findNormal(this->pModel->getNodes(),normal[0],normal[1],normal[2]);
                    double gx = elementGravity.x[elementID];
                    double gy = elementGravity.y[elementID];
                    double gz = elementGravity.z[elementID];
                    this->elementGravityMagnitude[elementID] = std::sqrt(gx*gx + gy*gy + gz*gz);
                }

                double ro = this->elementDensity[elementID];

                double fp = elementFreePressure[elementID];
                double gm = this->elementGravityMagnitude[elementID];

                for (uint intPoint=0;intPoint<nInp;intPoint++)
                {
                    const RElementShapeFunction &shapeFunc = RElement::getShapeFunction(element.getType(),intPoint);
                    const RRVector &N = shapeFunc.getN();
                    double detJ = this->shapeDerivations[elementID]->getJacobian(intPoint);
                    double integValue = detJ * shapeFunc.getW();

                    // Pressure is interpolated the same way as in the volume, otherwise fluid
                    // at rest would be pushed through the opening.
                    double densityHead = 0.0;
                    for (uint m=0;m<element.size();m++)
                    {
                        const uint nodeID = element.getNodeId(m);
                        densityHead += N[m] * (this->tracksInterface()
                                               ? this->nodeDensityHead[nodeID]
                                               : ro * this->freePressureNodeHeight[nodeID]);
                    }

                    for (uint m=0;m<element.size();m++)
                    {
                        uint m4 = m*4;

                        // Pressure vector
                        double value = N[m] * (fp + densityHead * gm) * integValue;
                        be[m4+0] -= value * normal[0];
                        be[m4+1] -= value * normal[1];
                        be[m4+2] -= value * normal[2];
                    }
                }
                if (this->pModel->getTimeSolver().getEnabled())
                {
                    be *= this->pModel->getTimeSolver().getCurrentTimeStepSize();
                }
            }

            if (R_ELEMENT_TYPE_IS_VOLUME(element.getType()))
            {
                if (!this->computableElements[elementID])
                {
                    continue;
                }
                this->computeElement(elementID,Ae,be,matrixManager);
            }
            this->applyLocalRotations(elementID,Ae);
            this->assemblyMatrix(elementID,Ae,be,Ap[omp_get_thread_num()],bp[omp_get_thread_num()]);
        }
        catch (const RError &rError)
        {
            #pragma omp critical
            {
                RLogger::error("%s\n",rError.getMessage().toUtf8().constData());
            }
            abort.store(true,std::memory_order_relaxed);
        }
    }

#pragma omp parallel for default(shared)
    for (int64_t i=0;i<int64_t(this->A.getNRows());i++)
    {
        for (int j=0;j<np;j++)
        {
            A.getVector(uint(i)).addVectorValues(Ap[j].getVector(uint(i)));
            this->b[uint(i)] += bp[j][uint(i)];
        }
    }

    this->buildStopWatch.pause();

    if (abort)
    {
        RLogger::unindent();
        throw RError(RError::Type::Application,R_ERROR_REF,"Failed to prepare matrix system.");
    }

    RLogger::unindent();
}

void RSolverFluid::solve()
{
    RLogger::info("Solving matrix system\n");
    RLogger::indent();

    if (RSolverFluid::verifyJacobianRequested && !this->jacobianVerified)
    {
        this->jacobianVerified = true;
        this->verifyJacobian();
    }

    // The residual assembled by prepare() belongs to the field as it stands
    // now, before this pass moves it, and decides how much of this pass's step
    // is worth taking.
    this->updateResidualAndRelaxation();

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

    this->nodeVelocity.x.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocity.y.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocity.z.resize(this->pModel->getNNodes(),0.0);
    this->nodePressure.resize(this->pModel->getNNodes(),0.0);
    this->nodeAcceleration.x.resize(this->pModel->getNNodes(),0.0);
    this->nodeAcceleration.y.resize(this->pModel->getNNodes(),0.0);
    this->nodeAcceleration.z.resize(this->pModel->getNNodes(),0.0);

    this->updateStopWatch.reset();
    this->updateStopWatch.resume();

    if (!this->pModel->getTimeSolver().getEnabled())
    {
        this->nodeVelocityOld.x = this->nodeVelocity.x;
        this->nodeVelocityOld.y = this->nodeVelocity.y;
        this->nodeVelocityOld.z = this->nodeVelocity.z;
    }

    // Update node velocities and pressures (parallelized).
    // The norm of the increment is accumulated on the way - it is what tells
    // whether the non-linear iteration has settled.
    double dvNorm2 = 0.0;
    double dpNorm2 = 0.0;
    const double omega = this->relaxation;

    #pragma omp parallel for default(shared) reduction(+:dvNorm2,dpNorm2)
    for (int64_t i=0;i<int64_t(this->pModel->getNNodes());i++)
    {
        uint nodeIdx = uint(i);
        uint position = 0;
        double dvx = 0.0;
        double dvy = 0.0;
        double dvz = 0.0;
        double dp = 0.0;

        if (this->nodeBook.getValue(4*nodeIdx+0,position))
        {
            dvx = this->x[position];
        }
        if (this->nodeBook.getValue(4*nodeIdx+1,position))
        {
            dvy = this->x[position];
        }
        if (this->nodeBook.getValue(4*nodeIdx+2,position))
        {
            dvz = this->x[position];
        }
        if (this->nodeBook.getValue(4*nodeIdx+3,position))
        {
            dp = this->x[position];
        }
        if (this->localRotations[nodeIdx].isActive())
        {
            RR3Vector v(dvx,dvy,dvz);
            this->localRotations[nodeIdx].rotateResultsVector(v);
            dvx = v[0];
            dvy = v[1];
            dvz = v[2];
        }

        // Only the relaxed share of the computed step is taken, and it is that
        // share - what the field actually moved by - which the convergence
        // measure below is built from.
        dvx *= omega;
        dvy *= omega;
        dvz *= omega;
        dp  *= omega;

        this->nodeVelocity.x[nodeIdx] += dvx;
        this->nodeVelocity.y[nodeIdx] += dvy;
        this->nodeVelocity.z[nodeIdx] += dvz;
        this->nodePressure[nodeIdx] += dp;

        dvNorm2 += dvx*dvx + dvy*dvy + dvz*dvz;
        dpNorm2 += dp*dp;
    }
    if (this->pModel->getTimeSolver().getEnabled())
    {
        double dt = this->pModel->getTimeSolver().getCurrentTimeStepSize();
        double invDt = 1.0 / dt;
        #pragma omp parallel for default(shared)
        for (int64_t i=0;i<int64_t(this->pModel->getNNodes());i++)
        {
            uint nodeIdx = uint(i);
            this->nodeAcceleration.x[nodeIdx] = (this->nodeVelocity.x[nodeIdx] - this->nodeVelocityOld.x[nodeIdx]) * invDt;
            this->nodeAcceleration.y[nodeIdx] = (this->nodeVelocity.y[nodeIdx] - this->nodeVelocityOld.y[nodeIdx]) * invDt;
            this->nodeAcceleration.z[nodeIdx] = (this->nodeVelocity.z[nodeIdx] - this->nodeVelocityOld.z[nodeIdx]) * invDt;
        }
    }

    // Compute new velocity norm (parallelized reduction)
    double u = 0.0;
    #pragma omp parallel for default(shared) reduction(+:u)
    for (int64_t i=0;i<int64_t(this->nodeVelocity.x.size());i++)
    {
        double vx = this->nodeVelocity.x[uint(i)];
        double vy = this->nodeVelocity.y[uint(i)];
        double vz = this->nodeVelocity.z[uint(i)];
        u += vx*vx + vy*vy + vz*vz;
    }
    u = std::sqrt(u);
    double p = RRVector::euclideanNorm(this->nodePressure);

    // Relative size of the Newton increment. The field has settled once the
    // step it takes is negligible against the field itself. Both norms are in
    // the same (downscaled) units, so the ratio is dimensionless and needs no
    // scale factor of its own.
    this->cvgV = std::sqrt(dvNorm2) / std::max(u,RConstants::eps);
    this->cvgP = std::sqrt(dpNorm2) / std::max(p,RConstants::eps);

    this->updateStopWatch.pause();

    RLogger::unindent();
}

void RSolverFluid::process()
{

}

void RSolverFluid::store()
{
    RLogger::info("Storing results\n");
    RLogger::indent();

    // Velocity
    uint velocityPos = this->pModel->findVariable(R_VARIABLE_VELOCITY);
    if (velocityPos == RConstants::eod)
    {
        velocityPos = this->pModel->addVariable(R_VARIABLE_VELOCITY);

        double umin = 0.0;
        double umax = 0.0;
        for (uint i=0;i<this->pModel->getNNodes();i++)
        {
            double u = RR3Vector(this->nodeVelocity.x[i],
                                 this->nodeVelocity.y[i],
                                 this->nodeVelocity.z[i]).length();
            if (i == 0)
            {
                umin = umax = u;
            }
            else
            {
                umin = std::min(umin,u);
                umax = std::max(umax,u);
            }
        }

        this->pModel->getVariable(velocityPos).getVariableData().setMinMaxDisplayValue(umin,umax);
    }
    RVariable &velocity =  this->pModel->getVariable(velocityPos);

    velocity.setApplyType(R_VARIABLE_APPLY_NODE);
    velocity.resize(3,this->pModel->getNNodes());
    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        velocity.setValue(0,i,this->nodeVelocity.x[i]);
        velocity.setValue(1,i,this->nodeVelocity.y[i]);
        velocity.setValue(2,i,this->nodeVelocity.z[i]);
    }

//    // Acceleration
//    uint accelerationPos = this->pModel->findVariable(R_VARIABLE_ACCELERATION);
//    if (accelerationPos == RConstants::eod)
//    {
//        accelerationPos = this->pModel->addVariable(R_VARIABLE_ACCELERATION);

//        double amin = 0.0;
//        double amax = 0.0;
//        for (uint i=0;i<this->nodeVelocity.x.size();i++)
//        {
//            double u = RR3Vector(this->nodeAcceleration.x[i],
//                                 this->nodeAcceleration.y[i],
//                                 this->nodeAcceleration.z[i]).length();
//            if (i == 0)
//            {
//                amin = amax = u;
//            }
//            else
//            {
//                amin = std::min(amin,u);
//                amax = std::max(amax,u);
//            }
//        }

//        this->pModel->getVariable(accelerationPos).getVariableData().setMinMaxDisplayValue(amin,amax);
//    }
//    RVariable &acceleration =  this->pModel->getVariable(accelerationPos);

//    acceleration.setApplyType(R_VARIABLE_APPLY_NODE);
//    acceleration.resize(3,this->pModel->getNNodes());
//    for (uint i=0;i<this->pModel->getNNodes();i++)
//    {
//        acceleration.setValue(0,i,this->nodeAcceleration.x[i]);
//        acceleration.setValue(1,i,this->nodeAcceleration.y[i]);
//        acceleration.setValue(2,i,this->nodeAcceleration.z[i]);
//    }

    // Pressure
    uint pressurePos = this->pModel->findVariable(R_VARIABLE_PRESSURE);
    if (pressurePos == RConstants::eod)
    {
        pressurePos = this->pModel->addVariable(R_VARIABLE_PRESSURE);

        this->pModel->getVariable(pressurePos).getVariableData().setMinMaxDisplayValue(
                    RStatistics::findMinimumValue(this->nodePressure),
                    RStatistics::findMaximumValue(this->nodePressure));
    }
    RVariable &pressure =  this->pModel->getVariable(pressurePos);

    pressure.setApplyType(R_VARIABLE_APPLY_NODE);
    pressure.resize(1,this->pModel->getNNodes());
    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        pressure.setValue(0,i,this->nodePressure[i]);
    }

    // Turbulent viscosity and dimensionless wall distance
    if (this->turbulent)
    {
        this->storeScalar(R_VARIABLE_TURBULENT_VISCOSITY,R_VARIABLE_APPLY_ELEMENT,this->elementTurbulentViscosity);
        this->storeScalar(R_VARIABLE_Y_PLUS,R_VARIABLE_APPLY_NODE,this->nodeYPlus);
    }
    if (this->usesKEpsilonModel())
    {
        this->storeScalar(R_VARIABLE_TURBULENT_KINETIC_ENERGY,R_VARIABLE_APPLY_NODE,this->kEpsilonModel.getNodeEnergy());
        this->storeScalar(R_VARIABLE_TURBULENT_DISSIPATION_RATE,R_VARIABLE_APPLY_NODE,this->kEpsilonModel.getNodeDissipation());
    }

    if (this->tracksInterface())
    {
        // Unit of the variable is per cent.
        RRVector percentage(this->interfaceModel.getNodeFraction());
        percentage *= 100.0;
        this->storeScalar(R_VARIABLE_VOF,R_VARIABLE_APPLY_NODE,percentage);
    }

    // Results of a previous run with other settings are stale.
    std::vector<RVariableType> staleTypes;
    if (!this->tracksInterface())
    {
        staleTypes.push_back(R_VARIABLE_VOF);
    }
    if (!this->turbulent)
    {
        staleTypes.push_back(R_VARIABLE_TURBULENT_VISCOSITY);
        staleTypes.push_back(R_VARIABLE_Y_PLUS);
    }
    if (!this->usesKEpsilonModel())
    {
        staleTypes.push_back(R_VARIABLE_TURBULENT_KINETIC_ENERGY);
        staleTypes.push_back(R_VARIABLE_TURBULENT_DISSIPATION_RATE);
    }
    for (RVariableType variableType : staleTypes)
    {
        uint position = this->pModel->findVariable(variableType);
        if (position != RConstants::eod)
        {
            this->pModel->removeVariable(position);
        }
    }

    RLogger::unindent();
}

void RSolverFluid::storeScalar(RVariableType variableType, RVariableApplyType applyType, const RRVector &values)
{
    uint position = this->pModel->findVariable(variableType);
    if (position == RConstants::eod)
    {
        position = this->pModel->addVariable(variableType);

        this->pModel->getVariable(position).getVariableData().setMinMaxDisplayValue(
                    RStatistics::findMinimumValue(values),
                    RStatistics::findMaximumValue(values));
    }
    RVariable &variable = this->pModel->getVariable(position);

    variable.setApplyType(applyType);
    variable.resize(1,uint(values.size()));
    for (uint i=0;i<values.size();i++)
    {
        variable.setValue(0,i,values[i]);
    }
}

void RSolverFluid::statistics()
{
    // The residual itself was computed at the start of this pass, before the
    // increment was applied - see updateResidualAndRelaxation().
    const double residual = this->residual;
    double convergence = residual - this->statsOldResidual;
    this->statsOldResidual = residual;

    std::vector<RIterationInfoValue> cvgValues;
    cvgValues.push_back(RIterationInfoValue("Solver residual",residual));
    cvgValues.push_back(RIterationInfoValue("Solver convergence",convergence));
    cvgValues.push_back(RIterationInfoValue("Velocity convergence",this->cvgV));
    cvgValues.push_back(RIterationInfoValue("Pressure convergence",this->cvgP));
    if (this->usesKEpsilonModel())
    {
        cvgValues.push_back(RIterationInfoValue("Turbulent kinetic energy convergence",this->kEpsilonModel.getEnergyConvergence()));
        cvgValues.push_back(RIterationInfoValue("Turbulent dissipation rate convergence",this->kEpsilonModel.getDissipationConvergence()));
    }
    if (this->tracksInterface())
    {
        cvgValues.push_back(RIterationInfoValue("Interface convergence",this->interfaceModel.getConvergence()));
    }

    RIterationInfo::writeToFile(this->convergenceFileName,this->statsCounter,cvgValues);

    this->printStats(R_VARIABLE_VELOCITY);
    this->printStats(R_VARIABLE_PRESSURE);
    if (this->turbulent)
    {
        this->printStats(R_VARIABLE_TURBULENT_VISCOSITY);
        this->printStats(R_VARIABLE_Y_PLUS);
    }
    if (this->usesKEpsilonModel())
    {
        this->printStats(R_VARIABLE_TURBULENT_KINETIC_ENERGY);
        this->printStats(R_VARIABLE_TURBULENT_DISSIPATION_RATE);
    }
    this->processMonitoringPoints();

    RLogger::info("Residual:      % -13g\n",residual);
    RLogger::info("Convergence-R: % -13g\n",convergence);
    RLogger::info("Convergence-V: % -13g\n",this->cvgV);
    RLogger::info("Convergence-P: % -13g\n",this->cvgP);
    if (this->usesKEpsilonModel())
    {
        RLogger::info("Convergence-K: % -13g\n",this->kEpsilonModel.getEnergyConvergence());
        RLogger::info("Convergence-E: % -13g\n",this->kEpsilonModel.getDissipationConvergence());
    }
    if (this->tracksInterface())
    {
        RLogger::info("Convergence-I: % -13g\n",this->interfaceModel.getConvergence());
    }
    if (this->taskCvgValue > 0.0)
    {
        RLogger::info("Relaxation:    % -13g\n",this->relaxation);
        RLogger::info("Residual ratio:% -13g (target %g)\n",
                      (this->residualFirst > RConstants::eps) ? this->residual / this->residualFirst : 0.0,
                      RSolverFluid::residualDropRatio);
        RLogger::info("Convergence target: % -13g%s\n",
                      this->taskCvgValue,
                      this->hasConverged() ? " (reached)" : "");
    }

    RLogger::info("Build time:        %9u [ms]\n",this->buildStopWatch.getMiliSeconds());
    RLogger::info("Solver time:       %9u [ms]\n",this->solverStopWatch.getMiliSeconds());
    RLogger::info("Update time:       %9u [ms]\n",this->updateStopWatch.getMiliSeconds());

    this->statsCounter++;
}

void RSolverFluid::findInputVectors()
{
    RBVector elementVelocitySetValues(this->pModel->getNElements(),false);
    RBVector elementPressureSetValues(this->pModel->getNElements(),false);

    this->elementVelocity.x.resize(this->pModel->getNElements(),0.0);
    this->elementVelocity.y.resize(this->pModel->getNElements(),0.0);
    this->elementVelocity.z.resize(this->pModel->getNElements(),0.0);
    this->nodeAcceleration.x.resize(this->pModel->getNNodes(),0.0);
    this->nodeAcceleration.y.resize(this->pModel->getNNodes(),0.0);
    this->nodeAcceleration.z.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocityOld.x.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocityOld.y.resize(this->pModel->getNNodes(),0.0);
    this->nodeVelocityOld.z.resize(this->pModel->getNNodes(),0.0);
    this->elementPressure.resize(this->pModel->getNElements(),0.0);

    // Apply initial conditions
    for (uint i=0;i<this->pModel->getNElementGroups();i++)
    {
        const RElementGroup *pElementGroup = this->pModel->getElementGroupPtr(i);
        if (!pElementGroup)
        {
            throw RError(RError::Type::Application,R_ERROR_REF,"Element group could not be found (%u of %u).",i,this->pModel->getNElementGroups());
        }

        if (this->firstRun)
        {
            // Apply initial conditions
            for (uint j=0;j<pElementGroup->getNInitialConditions();j++)
            {
                RR3Vector velocity(0.0,0.0,0.0);
                double pressure = 0.0;

                bool velocitySet = false;
                bool pressureSet = false;

                const RInitialCondition &ic = pElementGroup->getInitialCondition(j);

                if (ic.getType() == R_INITIAL_CONDITION_VELOCITY)
                {
                    uint icComponentPosition = ic.findComponentPosition(R_VARIABLE_VELOCITY_X);
                    if (icComponentPosition != RConstants::eod)
                    {
                        const RConditionComponent &conditionComponent = ic.getComponent(icComponentPosition);
                        velocity[0] = conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());
                    }

                    icComponentPosition = ic.findComponentPosition(R_VARIABLE_VELOCITY_Y);
                    if (icComponentPosition != RConstants::eod)
                    {
                        const RConditionComponent &conditionComponent = ic.getComponent(icComponentPosition);
                        velocity[1] = conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());
                    }

                    icComponentPosition = ic.findComponentPosition(R_VARIABLE_VELOCITY_Z);
                    if (icComponentPosition != RConstants::eod)
                    {
                        const RConditionComponent &conditionComponent = ic.getComponent(icComponentPosition);
                        velocity[2] = conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());
                    }
                    velocitySet = true;
                }
                else if (ic.getType() == R_INITIAL_CONDITION_PRESSURE)
                {
                    uint icComponentPosition = ic.findComponentPosition(R_VARIABLE_PRESSURE);
                    if (icComponentPosition == RConstants::eod)
                    {
                        continue;
                    }
                    const RConditionComponent &conditionComponent = ic.getComponent(icComponentPosition);
                    pressure = conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());
                    pressureSet = true;
                }

                if (!velocitySet && !pressureSet)
                {
                    continue;
                }

                for (uint k=0;k<pElementGroup->size();k++)
                {
                    if (velocitySet)
                    {
                        this->elementVelocity.x[pElementGroup->get(k)] = velocity[0];
                        this->elementVelocity.y[pElementGroup->get(k)] = velocity[1];
                        this->elementVelocity.z[pElementGroup->get(k)] = velocity[2];
                        elementVelocitySetValues[pElementGroup->get(k)] = true;
                    }
                    if (pressureSet)
                    {
                        this->elementPressure[pElementGroup->get(k)] = pressure;
                        elementPressureSetValues[pElementGroup->get(k)] = true;
                    }
                }
            }
        }
    }

    RBVector elementWall(this->pModel->getNElements(),false);
    RBVector elementFrictionlessWall(this->pModel->getNElements(),false);

    // Apply boundary conditions
    for (uint i=0;i<this->pModel->getNElementGroups();i++)
    {
        const RElementGroup *pElementGroup = this->pModel->getElementGroupPtr(i);
        if (!pElementGroup)
        {
            throw RError(RError::Type::Application,R_ERROR_REF,"Element group could not be found (%u of %u).",i,this->pModel->getNElementGroups());
        }
        // Apply boundary conditions
        for (uint j=0;j<pElementGroup->getNBoundaryConditions();j++)
        {
            RR3Vector velocity(0.0,0.0,0.0);
            double pressure = 0.0;

            bool wallSet = false;
            bool frictionlessWallSet = false;
            bool velocitySet = false;
            bool pressureSet = false;

            const RBoundaryCondition &bc = pElementGroup->getBoundaryCondition(j);

            if (bc.getType() == R_BOUNDARY_CONDITION_WALL)
            {
                wallSet = true;
                velocitySet = true;
            }
            else if (bc.getType() == R_BOUNDARY_CONDITION_WALL_FRICTIONLESS)
            {
                frictionlessWallSet = true;
            }
            else if (bc.getType() == R_BOUNDARY_CONDITION_INFLOW_VELOCITY)
            {
                uint bcComponentPosition = bc.findComponentPosition(R_VARIABLE_VELOCITY);
                if (bcComponentPosition == RConstants::eod)
                {
                    continue;
                }
                const RConditionComponent &conditionComponent = bc.getComponent(bcComponentPosition);
                double value = conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());
                RR3Vector normal;

                const RSurface *pSurface = static_cast<const RSurface*>(pElementGroup);
                pSurface->findAverageNormal(this->pModel->getNodes(),this->pModel->getElements(),normal);

                if (pSurface->size() > 0)
                {
                    if (!this->inwardElements[pSurface->get(0)])
                    {
                        normal *= -1.0;
                    }
                }

                velocity[0] = value * normal[0];
                velocity[1] = value * normal[1];
                velocity[2] = value * normal[2];
                velocitySet = true;
            }
            else if (bc.getType() == R_BOUNDARY_CONDITION_INFLOW_VOLURATE)
            {
                uint bcComponentPosition = bc.findComponentPosition(R_VARIABLE_VOLUME_FLOW_RATE);
                if (bcComponentPosition == RConstants::eod)
                {
                    continue;
                }
                const RConditionComponent &conditionComponent = bc.getComponent(bcComponentPosition);
                double volumetricFlowRate = conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());

                const RSurface *pSurface = static_cast<const RSurface*>(pElementGroup);

                double area = pSurface->findArea(this->pModel->getNodes(),this->pModel->getElements());
                double value = volumetricFlowRate / area;

                RR3Vector normal;
                pSurface->findAverageNormal(this->pModel->getNodes(),this->pModel->getElements(),normal);

                if (pSurface->size() > 0)
                {
                    if (!this->inwardElements[pSurface->get(0)])
                    {
                        normal *= -1.0;
                    }
                }

                velocity[0] = value * normal[0];
                velocity[1] = value * normal[1];
                velocity[2] = value * normal[2];
                velocitySet = true;
            }
            else if (bc.getType() == R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT)
            {
                uint bcComponentPosition = bc.findComponentPosition(R_VARIABLE_PRESSURE);
                if (bcComponentPosition == RConstants::eod)
                {
                    continue;
                }
                const RConditionComponent &conditionComponent = bc.getComponent(bcComponentPosition);
                pressure = conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());
                pressureSet = true;
            }
//            else if (bc.getType() == R_BOUNDARY_CONDITION_PRESSURE_IMPLICIT)
//            {
//                uint bcComponentPosition = bc.findComponentPosition(R_VARIABLE_PRESSURE);
//                if (bcComponentPosition == RConstants::eod)
//                {
//                    continue;
//                }
//                const RConditionComponent &conditionComponent = bc.getComponent(bcComponentPosition);
//                pressure = conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());
//                pressureSet = true;
//            }

            if (!wallSet && !frictionlessWallSet && !velocitySet && !pressureSet)
            {
                continue;
            }

            for (uint k=0;k<pElementGroup->size();k++)
            {
                elementWall[pElementGroup->get(k)] = wallSet;
                elementFrictionlessWall[pElementGroup->get(k)] = frictionlessWallSet;

                if (velocitySet)
                {
                    this->elementVelocity.x[pElementGroup->get(k)] = velocity[0];
                    this->elementVelocity.y[pElementGroup->get(k)] = velocity[1];
                    this->elementVelocity.z[pElementGroup->get(k)] = velocity[2];
                    elementVelocitySetValues[pElementGroup->get(k)] = true;
                }
                if (pressureSet)
                {
                    this->elementPressure[pElementGroup->get(k)] = pressure;
                    elementPressureSetValues[pElementGroup->get(k)] = true;
                }
            }
        }
    }

    RBVector elementGravitySetValues;

    this->generateVariableVector(R_VARIABLE_G_ACCELERATION_X,this->elementGravity.x,elementGravitySetValues,true,true,true);
    this->generateVariableVector(R_VARIABLE_G_ACCELERATION_Y,this->elementGravity.y,elementGravitySetValues,true,true,true);
    this->generateVariableVector(R_VARIABLE_G_ACCELERATION_Z,this->elementGravity.z,elementGravitySetValues,true,true,true);

    this->pModel->convertElementToNodeVector(this->elementVelocity.x,elementVelocitySetValues,this->nodeVelocity.x,true);
    this->pModel->convertElementToNodeVector(this->elementVelocity.y,elementVelocitySetValues,this->nodeVelocity.y,true);
    this->pModel->convertElementToNodeVector(this->elementVelocity.z,elementVelocitySetValues,this->nodeVelocity.z,true);
    this->pModel->convertElementToNodeVector(this->elementPressure,elementPressureSetValues,this->nodePressure,true);

    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (elementWall[i])
        {
            for (uint j=0;j<rElement.size();j++)
            {
                this->nodeVelocity.x[rElement.getNodeId(j)] = 0.0;
                this->nodeVelocity.y[rElement.getNodeId(j)] = 0.0;
                this->nodeVelocity.z[rElement.getNodeId(j)] = 0.0;
            }
        }
        if (elementFrictionlessWall[i])
        {
            RR3Vector elementNormal;
            rElement.findNormal(this->pModel->getNodes(),elementNormal[0],elementNormal[1],elementNormal[2]);

            bool hasX = false;
            bool hasY = false;
            bool hasZ = false;

            if (std::fabs(elementNormal[0]) > std::fabs(elementNormal[1]) && std::fabs(elementNormal[0]) > std::fabs(elementNormal[2]))
            {
                hasX = true;
            }
            else
            {
                if (std::fabs(elementNormal[1]) > std::fabs(elementNormal[0]) && std::fabs(elementNormal[1]) > std::fabs(elementNormal[2]))
                {
                    hasY = true;
                }
                else
                {
                    hasZ = true;
                }
            }

            for (uint j=0;j<rElement.size();j++)
            {
                if (hasX)
                {
                    this->nodeVelocity.x[rElement.getNodeId(j)] = 0.0;
                }
                if (hasY)
                {
                    this->nodeVelocity.y[rElement.getNodeId(j)] = 0.0;
                }
                if (hasZ)
                {
                    this->nodeVelocity.z[rElement.getNodeId(j)] = 0.0;
                }
            }
        }
    }

    this->nodeVelocityOld.x = this->nodeVelocity.x;
    this->nodeVelocityOld.y = this->nodeVelocity.y;
    this->nodeVelocityOld.z = this->nodeVelocity.z;

    // The step starts where the previous one ended, so there is no velocity
    // change to give an acceleration yet. The one of the previous step must not
    // enter the first pass.
    this->nodeAcceleration.x.fill(0.0);
    this->nodeAcceleration.y.fill(0.0);
    this->nodeAcceleration.z.fill(0.0);
}

void RSolverFluid::generateNodeBook()
{
    this->nodeBook.resize(this->pModel->getNNodes()*4);
    this->nodeBook.initialize();
    RBVector disabledPositions(this->nodeBook.size(),false);

    for (uint i=0;i<this->pModel->getNElementGroups();i++)
    {
        const RElementGroup *pElementGroup = this->pModel->getElementGroupPtr(i);
        if (!pElementGroup)
        {
            throw RError(RError::Type::Application,R_ERROR_REF,"Element group could not be found (%u of %u).",i,this->pModel->getNElementGroups());
        }
        bool hasVelocityX = false;
        bool hasVelocityY = false;
        bool hasVelocityZ = false;
        bool hasFriction = false;
        bool hasPressure = false;
        for (uint j=0;j<pElementGroup->getNBoundaryConditions();j++)
        {
            const RBoundaryCondition &bc = pElementGroup->getBoundaryCondition(j);
            if (RBoundaryCondition::getProblemTypeMask(bc.getType()) & R_PROBLEM_FLUID)
            {
                if (bc.getType() == R_BOUNDARY_CONDITION_INFLOW_VELOCITY ||
                    bc.getType() == R_BOUNDARY_CONDITION_INFLOW_VOLURATE ||
                    bc.getType() == R_BOUNDARY_CONDITION_WALL)
                {
                    hasVelocityX = true;
                    hasVelocityY = true;
                    hasVelocityZ = true;
                }
                if (bc.getType() == R_BOUNDARY_CONDITION_WALL_FRICTIONLESS)
                {
                    hasFriction = true;
                }
                if (bc.getType() == R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT)
                {
                    hasPressure = true;
                }
            }
        }
        if (!hasVelocityX && !hasVelocityY && !hasVelocityZ && !hasFriction && !hasPressure)
        {
            continue;
        }
        for (int64_t j=0;j<pElementGroup->size();j++)
        {
            uint elementID = pElementGroup->get(uint(j));
            const RElement &rElement = this->pModel->getElement(elementID);

            bool elementHasVelocityX = hasVelocityX;
            bool elementHasVelocityY = hasVelocityY;
            bool elementHasVelocityZ = hasVelocityZ;

            if (hasFriction)
            {
                RR3Vector elementNormal;
                rElement.findNormal(this->pModel->getNodes(),elementNormal[0],elementNormal[1],elementNormal[2]);

                if (std::fabs(elementNormal[0]) > std::fabs(elementNormal[1]) && std::fabs(elementNormal[0]) > std::fabs(elementNormal[2]))
                {
                    elementHasVelocityX = true;
                }
                else
                {
                    if (std::fabs(elementNormal[1]) > std::fabs(elementNormal[0]) && std::fabs(elementNormal[1]) > std::fabs(elementNormal[2]))
                    {
                        elementHasVelocityY = true;
                    }
                    else
                    {
                        elementHasVelocityZ = true;
                    }
                }
            }
            for (uint k=0;k<rElement.size();k++)
            {
                uint nodeId = rElement.getNodeId(k);
                if (elementHasVelocityX)
                {
                    disabledPositions[4*nodeId+0] = true;
                }
                if (elementHasVelocityY)
                {
                    disabledPositions[4*nodeId+1] = true;
                }
                if (elementHasVelocityZ)
                {
                    disabledPositions[4*nodeId+2] = true;
                }
                if (hasPressure)
                {
                    disabledPositions[4*nodeId+3] = true;
                }
            }
        }
    }
    RBVector computableNodes(this->pModel->getNNodes(),false);
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        if (this->computableElements[i])
        {
            const RElement &rElement = this->pModel->getElement(i);
            for (uint j=0;j<rElement.size();j++)
            {
                computableNodes[rElement.getNodeId(j)] = true;
            }
        }
    }
    for (uint i=0;i<computableNodes.size();i++)
    {
        if (!computableNodes[i])
        {
            disabledPositions[4*i+0] = true;
            disabledPositions[4*i+1] = true;
            disabledPositions[4*i+2] = true;
            disabledPositions[4*i+3] = true;
        }
    }

    RSolverGeneric::rebuildNodeBook(this->nodeBook,disabledPositions);
}

void RSolverFluid::computeFreePressureNodeHeight()
{
    this->freePressureNodeHeight.resize(this->pModel->getNNodes());
    this->freePressureNodeHeight.fill(0.0);

    // Based on average gravity vector on surface elements.

    RR3Vector g(0.0,0.0,0.0);

    for (uint i=0;i<this->pModel->getNSurfaces();i++)
    {
        const RSurface &rSurface = this->pModel->getSurface(i);

        if (!rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_PRESSURE_IMPLICIT))
        {
            continue;
        }

        if (rSurface.hasEnvironmentCondition(R_ENVIRONMENT_CONDITION_G_ACCELERATION))
        {
            const REnvironmentCondition &ec = rSurface.getEnvironmentCondition(R_ENVIRONMENT_CONDITION_G_ACCELERATION);
            uint componentPosition = 0;
            componentPosition = ec.findComponentPosition(R_VARIABLE_G_ACCELERATION_X);
            if (componentPosition != RConstants::eod)
            {
                const RConditionComponent &conditionComponent = ec.getComponent(componentPosition);
                g[0] += conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());
            }
            componentPosition = ec.findComponentPosition(R_VARIABLE_G_ACCELERATION_Y);
            if (componentPosition != RConstants::eod)
            {
                const RConditionComponent &conditionComponent = ec.getComponent(componentPosition);
                g[1] += conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());
            }
            componentPosition = ec.findComponentPosition(R_VARIABLE_G_ACCELERATION_Z);
            if (componentPosition != RConstants::eod)
            {
                const RConditionComponent &conditionComponent = ec.getComponent(componentPosition);
                g[2] += conditionComponent.get(this->pModel->getTimeSolver().getCurrentTime());
            }
        }
    }
    g.normalize();

    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        const RNode &rNode = this->pModel->getNode(i);
        this->freePressureNodeHeight[i] = rNode.getX()*g[0]
                                        + rNode.getY()*g[1]
                                        + rNode.getZ()*g[2];
    }

    double md = RStatistics::findMinimumValue(this->freePressureNodeHeight);

    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        this->freePressureNodeHeight[i] -= md;
        this->freePressureNodeHeight[i] = std::fabs(this->freePressureNodeHeight[i]);
    }
}

void RSolverFluid::computeShapeDerivatives()
{
    uint ne = this->pModel->getNElements();
    this->shapeDerivations.resize(ne,nullptr);

    #pragma omp parallel for default(shared)
    for (int64_t i=0;i<int64_t(ne);i++)
    {
        uint elementID = uint(i);

        const RElement &rElement = this->pModel->getElement(elementID);
//        if (R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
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

void RSolverFluid::clearShapeDerivatives()
{
    for (uint i=0;i<this->shapeDerivations.size();i++)
    {
        delete this->shapeDerivations[i];
    }
    this->shapeDerivations.clear();
}

bool RSolverFluid::computeWallDistance()
{
    const uint nn = this->pModel->getNNodes();
    const uint ne = this->pModel->getNElements();

    this->wallNodes.resize(nn);
    this->wallNodes.fill(false);
    this->nodeWallDistance.resize(nn);
    this->nodeWallDistance.fill(0.0);
    this->elementWallDistance.resize(ne);
    this->elementWallDistance.fill(0.0);

    // Only walls the fluid touches count.
    RBVector fluidNodes(nn,false);
    for (uint i=0;i<ne;i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (!this->computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            continue;
        }
        for (uint j=0;j<rElement.size();j++)
        {
            fluidNodes[rElement.getNodeId(j)] = true;
        }
    }

    auto nodePosition = [this](uint nodeID)
    {
        const RNode &rNode = this->pModel->getNode(nodeID);
        return RR3Vector(rNode.getX(),rNode.getY(),rNode.getZ());
    };

    RWallDistance wallDistance;
    for (uint i=0;i<this->pModel->getNElementGroups();i++)
    {
        const RElementGroup *pElementGroup = this->pModel->getElementGroupPtr(i);
        if (!pElementGroup || !pElementGroup->hasBoundaryCondition(R_BOUNDARY_CONDITION_WALL))
        {
            continue;
        }
        for (uint j=0;j<pElementGroup->size();j++)
        {
            const RElement &rElement = this->pModel->getElement(pElementGroup->get(j));
            const uint nen = rElement.size();

            bool touchesFluid = (nen > 0);
            for (uint k=0;k<nen;k++)
            {
                touchesFluid = touchesFluid && fluidNodes[rElement.getNodeId(k)];
            }
            if (!touchesFluid)
            {
                continue;
            }
            for (uint k=0;k<nen;k++)
            {
                this->wallNodes[rElement.getNodeId(k)] = true;
            }
            // A fan of triangles. Lines and points make triangles with
            // coincident vertices.
            const RR3Vector v1(nodePosition(rElement.getNodeId(0)));
            for (uint k=1;k==1 || k+1<nen;k++)
            {
                wallDistance.addTriangle(v1,
                                         nodePosition(rElement.getNodeId(std::min(k,nen-1))),
                                         nodePosition(rElement.getNodeId(std::min(k+1,nen-1))));
            }
        }
    }

    if (wallDistance.isEmpty())
    {
        return false;
    }
    wallDistance.build();

    #pragma omp parallel for default(shared)
    for (int64_t i=0;i<int64_t(nn);i++)
    {
        if (fluidNodes[uint(i)] && !this->wallNodes[uint(i)])
        {
            this->nodeWallDistance[uint(i)] = wallDistance.findDistance(nodePosition(uint(i)));
        }
    }
    #pragma omp parallel for default(shared)
    for (int64_t i=0;i<int64_t(ne);i++)
    {
        const RElement &rElement = this->pModel->getElement(uint(i));
        if (!this->computableElements[uint(i)] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            continue;
        }
        RR3Vector center(0.0,0.0,0.0);
        for (uint j=0;j<rElement.size();j++)
        {
            const RR3Vector position(nodePosition(rElement.getNodeId(j)));
            for (uint k=0;k<3;k++)
            {
                center[k] += position[k] / double(rElement.size());
            }
        }
        this->elementWallDistance[uint(i)] = wallDistance.findDistance(center);
    }
    return true;
}

bool RSolverFluid::tracksInterface() const
{
    return this->pModel->getProblemSetup().getFluidSetup().getInterfaceTracking();
}

//! Volume fraction of an interface which is half as thick.
static double findThinFraction(double fraction)
{
    const double f = std::clamp(fraction,0.0,1.0);
    return f*f / (f*f + (1.0 - f)*(1.0 - f));
}

//! How much an element through which the interface passes is divided between the fluids, from
//! 0 to 1. Thickness of the interface does not matter under a gas, which has almost no
//! inertia. Dividing would only make forces on it jump when the interface passes nodes.
static double findDivision(double density1, double density2)
{
    return std::clamp((density2 / density1 - 0.002) / 0.018,0.0,1.0);
}

void RSolverFluid::initializeInterface()
{
    if (!this->pModel->getTimeSolver().getEnabled())
    {
        throw RError(RError::Type::Application,R_ERROR_REF,"Interface of two fluids can be tracked only in a transient analysis.");
    }
    if (this->turbulent)
    {
        throw RError(RError::Type::Application,R_ERROR_REF,"Interface of two fluids can not be tracked in a turbulent flow.");
    }

    this->fluidPair.find(*this->pModel,this->computableElements);
    const RRVector &elementFraction = this->fluidPair.getElementFraction();

    this->interfaceModel.meshChanged();
    this->interfaceModel.initialize({ *this->pModel, this->computableElements, this->shapeDerivations, this->nodeVelocity },elementFraction);
    this->nodeInitialFraction = this->interfaceModel.getNodeFraction();
    this->findSlidingNodes();
    if (this->findSurfaceTension() > 0.0)
    {
        this->interfaceModel.formProfile({ *this->pModel, this->computableElements, this->shapeDerivations, this->nodeVelocity },elementFraction);
    }
    else
    {
        for (uint i=0;i<this->pModel->getNSurfaces();i++)
        {
            if (this->pModel->getSurface(i).hasBoundaryCondition(R_BOUNDARY_CONDITION_CONTACT_ANGLE))
            {
                RLogger::warning("Contact angle is not used because surface tension is zero.\n");
                break;
            }
        }
    }

    // A restarted analysis and a changed mesh continue from the results.
    if (!this->firstRun && this->pModel->findVariable(R_VARIABLE_VOF) != RConstants::eod)
    {
        RRVector fraction;
        this->recoverVariable(R_VARIABLE_VOF,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),0,fraction,0.0);
        fraction *= 0.01;
        this->interfaceModel.setNodeFraction(fraction);
    }
}

void RSolverFluid::checkInterfaceTimeStep()
{
    if (this->longInterfaceStepReported)
    {
        return;
    }
    const double dt = this->pModel->getTimeSolver().getCurrentTimeStepSize();
    const double surfaceTension = this->findSurfaceTension();
    double ratio = 0.0;
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        if (!this->computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(this->pModel->getElement(i).getType()))
        {
            continue;
        }
        const double g = std::sqrt(std::pow(this->elementGravity.x[i],2) +
                                   std::pow(this->elementGravity.y[i],2) +
                                   std::pow(this->elementGravity.z[i],2));
        ratio = std::max(ratio,dt * std::sqrt(g / this->elementScales[i]) / RSolverFluid::maxInterfaceStepRatio);

        if (surfaceTension > 0.0)
        {
            const double t = this->elementTemperature[i];
            const double density = RFluidPair::findMaterialValue(this->fluidPair.getDenser(*this->pModel),RMaterialProperty::Density,t)
                                 + RFluidPair::findMaterialValue(this->fluidPair.getLighter(*this->pModel),RMaterialProperty::Density,t);
            ratio = std::max(ratio,dt * std::sqrt(4.0 * RConstants::pi * surfaceTension / (density * std::pow(this->elementScales[i],3)))
                                      / RSolverFluid::maxCapillaryStepRatio);
        }
    }
    if (ratio > 1.0)
    {
        RLogger::warning("Time step is too long for waves on the interface between fluids. "
                         "Solution may not converge, time step should be %g times shorter.\n",
                         ratio);
        this->longInterfaceStepReported = true;
    }
}

void RSolverFluid::findSlidingNodes()
{
    const uint nn = this->pModel->getNNodes();
    this->slidingNodes.clear();

    RBVector fluidNodes(nn,false);
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (this->computableElements[i] && R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            for (uint j=0;j<rElement.size();j++)
            {
                fluidNodes[rElement.getNodeId(j)] = true;
            }
        }
    }

    std::vector<uint> positions(nn,RConstants::eod);
    for (uint i=0;i<this->pModel->getNSurfaces();i++)
    {
        const RSurface &rSurface = this->pModel->getSurface(i);
        if (!rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_WALL))
        {
            continue;
        }
        for (uint j=0;j<rSurface.size();j++)
        {
            const RElement &rElement = this->pModel->getElement(rSurface.get(j));
            for (uint k=0;k<rElement.size();k++)
            {
                const uint nodeID = rElement.getNodeId(k);
                if (fluidNodes[nodeID] && positions[nodeID] == RConstants::eod)
                {
                    positions[nodeID] = uint(this->slidingNodes.size());
                    this->slidingNodes.push_back(nodeID);
                }
            }
        }
    }

    // Normals are kept perpendicular to each other. Faces of a curved wall differ
    // less than what makes a new direction.
    const double minDirectionChange = 0.5;
    this->slidingNodeNWalls.assign(this->slidingNodes.size(),0);
    this->slidingNodeNormals.assign(this->slidingNodes.size(),{});
    for (uint i=0;i<this->pModel->getNSurfaces();i++)
    {
        const RSurface &rSurface = this->pModel->getSurface(i);
        if (!rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_WALL) &&
            !rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS))
        {
            continue;
        }
        for (uint j=0;j<rSurface.size();j++)
        {
            const RElement &rElement = this->pModel->getElement(rSurface.get(j));
            RR3Vector elementNormal;
            rElement.findNormal(this->pModel->getNodes(),elementNormal[0],elementNormal[1],elementNormal[2]);
            for (uint k=0;k<rElement.size();k++)
            {
                const uint position = positions[rElement.getNodeId(k)];
                if (position == RConstants::eod || this->slidingNodeNWalls[position] == 3)
                {
                    continue;
                }
                RR3Vector normal(elementNormal);
                for (uint l=0;l<this->slidingNodeNWalls[position];l++)
                {
                    const RR3Vector &other = this->slidingNodeNormals[position][l];
                    const double share = normal[0]*other[0] + normal[1]*other[1] + normal[2]*other[2];
                    for (uint m=0;m<3;m++)
                    {
                        normal[m] -= share * other[m];
                    }
                }
                const double length = normal.length();
                if (length > minDirectionChange)
                {
                    normal *= 1.0 / length;
                    this->slidingNodeNormals[position][this->slidingNodeNWalls[position]++] = normal;
                }
            }
        }
    }
}

void RSolverFluid::findContactWalls()
{
    typedef struct { uint count; RR3Vector inner; } Side;
    typedef std::array<uint,3> Face;
    const auto findFace = [](uint n1, uint n2, uint n3)
    {
        Face face = { n1, n2, n3 };
        std::sort(face.begin(),face.end());
        return face;
    };

    // Side of walls on which the fluid is.
    std::map<Face,Side> faces;
    for (uint i=0;i<this->pModel->getNSurfaces();i++)
    {
        const RSurface &rSurface = this->pModel->getSurface(i);
        if (!rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_WALL) &&
            !rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS))
        {
            if (rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_CONTACT_ANGLE) && this->pModel->getTimeSolver().getCurrentTimeStep() == 0)
            {
                RLogger::warning("Contact angle on surface \'%s\' is not used because the surface is not a wall.\n",
                                 rSurface.getName().toUtf8().constData());
            }
            continue;
        }
        for (uint j=0;j<rSurface.size();j++)
        {
            const RElement &rElement = this->pModel->getElement(rSurface.get(j));
            if (rElement.size() == 3)
            {
                faces[findFace(rElement.getNodeId(0),rElement.getNodeId(1),rElement.getNodeId(2))] = { 0, RR3Vector(0.0,0.0,0.0) };
            }
        }
    }
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (!this->computableElements[i] || rElement.getType() != R_ELEMENT_TETRA1)
        {
            continue;
        }
        for (uint j=0;j<4;j++)
        {
            const auto iter = faces.find(findFace(rElement.getNodeId((j+1)%4),rElement.getNodeId((j+2)%4),rElement.getNodeId((j+3)%4)));
            if (iter != faces.end())
            {
                const RNode &rNode = this->pModel->getNode(rElement.getNodeId(j));
                iter->second.count++;
                iter->second.inner = RR3Vector(rNode.getX(),rNode.getY(),rNode.getZ());
            }
        }
    }

    std::vector<RInterfaceModel::Wall> walls;
    for (uint i=0;i<this->pModel->getNSurfaces();i++)
    {
        const RSurface &rSurface = this->pModel->getSurface(i);
        if (!rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_WALL) &&
            !rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_WALL_FRICTIONLESS))
        {
            continue;
        }
        double angle = 90.0;
        if (rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_CONTACT_ANGLE))
        {
            const RBoundaryCondition &bc = rSurface.getBoundaryCondition(R_BOUNDARY_CONDITION_CONTACT_ANGLE);
            const uint position = bc.findComponentPosition(R_VARIABLE_CONTACT_ANGLE);
            if (position != RConstants::eod)
            {
                angle = bc.getComponent(position).get(this->pModel->getTimeSolver().getCurrentTime());
            }
            if (!(angle >= 0.0 && angle <= 180.0))
            {
                throw RError(RError::Type::Application,R_ERROR_REF,
                             "Contact angle on surface \'%s\' is %g degrees, but it has to be from 0 to 180.",
                             rSurface.getName().toUtf8().constData(),angle);
            }
        }
        for (uint j=0;j<rSurface.size();j++)
        {
            const RElement &rElement = this->pModel->getElement(rSurface.get(j));
            if (rElement.size() != 3)
            {
                continue;
            }
            const Side &side = faces[findFace(rElement.getNodeId(0),rElement.getNodeId(1),rElement.getNodeId(2))];
            if (side.count == 0)
            {
                continue;
            }
            RR3Vector normal;
            rElement.findNormal(this->pModel->getNodes(),normal[0],normal[1],normal[2]);
            const RNode &rNode = this->pModel->getNode(rElement.getNodeId(0));
            if (normal[0] * (side.inner[0] - rNode.getX()) +
                normal[1] * (side.inner[1] - rNode.getY()) +
                normal[2] * (side.inner[2] - rNode.getZ()) > 0.0)
            {
                normal *= -1.0;
            }
            // A wall inside of the fluid has no outer side.
            const double cosAngle = (side.count == 1) ? std::cos(angle * RConstants::pi / 180.0) : 0.0;
            for (uint k=0;k<3;k++)
            {
                walls.push_back({ rElement.getNodeId(k), normal, cosAngle });
            }
        }
    }
    this->interfaceModel.setWalls(walls,this->pModel->getNNodes());
}

double RSolverFluid::findSurfaceTension() const
{
    return this->pModel->getProblemSetup().getFluidSetup().getSurfaceTension()
         * this->scales.getKilogram() / std::pow(this->scales.getSecond(),2);
}

void RSolverFluid::findInterfaceVelocity(RSolverCartesianVector<RRVector> &velocity) const
{
    velocity = this->nodeVelocity;
    if (this->slidingNodes.empty())
    {
        return;
    }

    const uint nn = this->pModel->getNNodes();
    std::vector<uint> positions(nn,RConstants::eod);
    for (uint i=0;i<this->slidingNodes.size();i++)
    {
        positions[this->slidingNodes[i]] = i;
    }

    // A node in a corner may have only other nodes of walls around. It takes velocity
    // from them in the next round.
    std::vector<uint> waiting(this->slidingNodes);
    while (!waiting.empty())
    {
        std::vector<RR3Vector> sum(this->slidingNodes.size(),RR3Vector(0.0,0.0,0.0));
        std::vector<uint> count(this->slidingNodes.size(),0);
        for (uint i=0;i<this->pModel->getNElements();i++)
        {
            const RElement &rElement = this->pModel->getElement(i);
            if (!this->computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
            {
                continue;
            }
            for (uint j=0;j<rElement.size();j++)
            {
                const uint position = positions[rElement.getNodeId(j)];
                if (position == RConstants::eod)
                {
                    continue;
                }
                for (uint k=0;k<rElement.size();k++)
                {
                    const uint nodeID = rElement.getNodeId(k);
                    if (positions[nodeID] == RConstants::eod)
                    {
                        sum[position][0] += velocity.x[nodeID];
                        sum[position][1] += velocity.y[nodeID];
                        sum[position][2] += velocity.z[nodeID];
                        count[position]++;
                    }
                }
            }
        }

        std::vector<uint> remaining;
        std::vector<uint> found;
        for (uint nodeID : waiting)
        {
            const uint position = positions[nodeID];
            if (count[position] == 0)
            {
                remaining.push_back(nodeID);
                continue;
            }
            RR3Vector v(sum[position]);
            v *= 1.0 / double(count[position]);
            for (uint i=0;i<this->slidingNodeNWalls[position];i++)
            {
                const RR3Vector &normal = this->slidingNodeNormals[position][i];
                const double share = v[0]*normal[0] + v[1]*normal[1] + v[2]*normal[2];
                for (uint j=0;j<3;j++)
                {
                    v[j] -= share * normal[j];
                }
            }
            velocity.x[nodeID] = v[0];
            velocity.y[nodeID] = v[1];
            velocity.z[nodeID] = v[2];
            found.push_back(nodeID);
        }
        if (found.empty())
        {
            break;
        }
        for (uint nodeID : found)
        {
            positions[nodeID] = RConstants::eod;
        }
        waiting.swap(remaining);
    }
}

void RSolverFluid::findInflowNodes(const RSolverCartesianVector<RRVector> &velocity, RBVector &inflowNodes, RRVector &inflowFraction) const
{
    const uint nn = this->pModel->getNNodes();
    inflowNodes.resize(nn);
    inflowNodes.fill(false);
    inflowFraction = this->nodeInitialFraction;

    // Inward flow through the part of an opening which belongs to a node.
    std::vector<double> flowRate(nn,0.0);
    for (uint i=0;i<this->pModel->getNSurfaces();i++)
    {
        const RSurface &rSurface = this->pModel->getSurface(i);
        const bool inflow = rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_INFLOW_VELOCITY) ||
                            rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_INFLOW_VOLURATE);
        const bool opening = rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_PRESSURE_EXPLICIT) ||
                             rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_PRESSURE_IMPLICIT);
        if (!inflow && !opening)
        {
            continue;
        }
        double fraction = 0.0;
        bool fractionSet = false;
        if (rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_VOLUME_FRACTION))
        {
            const RBoundaryCondition &bc = rSurface.getBoundaryCondition(R_BOUNDARY_CONDITION_VOLUME_FRACTION);
            const uint position = bc.findComponentPosition(R_VARIABLE_VOF);
            if (position != RConstants::eod)
            {
                fraction = std::clamp(0.01 * bc.getComponent(position).get(this->pModel->getTimeSolver().getCurrentTime()),0.0,1.0);
                fractionSet = true;
            }
        }
        for (uint j=0;j<rSurface.size();j++)
        {
            const RElement &rElement = this->pModel->getElement(rSurface.get(j));
            RR3Vector normal;
            rElement.findNormal(this->pModel->getNodes(),normal[0],normal[1],normal[2]);
            double area = 0.0;
            rElement.findArea(this->pModel->getNodes(),area);
            if (!this->inwardElements[rSurface.get(j)])
            {
                area = -area;
            }
            for (uint k=0;k<rElement.size();k++)
            {
                const uint nodeID = rElement.getNodeId(k);
                flowRate[nodeID] += area * (velocity.x[nodeID] * normal[0] +
                                            velocity.y[nodeID] * normal[1] +
                                            velocity.z[nodeID] * normal[2]);
                if (fractionSet)
                {
                    inflowFraction[nodeID] = fraction;
                }
            }
        }
    }
    for (uint i=0;i<nn;i++)
    {
        inflowNodes[i] = (flowRate[i] > 0.0);
    }
}

void RSolverFluid::moveInterface()
{
    if (this->meshChanged)
    {
        this->initializeInterface();
    }

    const RTimeSolver &rTimeSolver = this->pModel->getTimeSolver();
    if (this->interfaceTimeStep != rTimeSolver.getCurrentTimeStep())
    {
        this->interfaceModel.startTimeStep();
        this->interfaceTimeStep = rTimeSolver.getCurrentTimeStep();
    }

    if (this->taskIteration == 0)
    {
        this->checkInterfaceTimeStep();
        if (this->findSurfaceTension() > 0.0)
        {
            this->findContactWalls();
        }
    }

    RSolverCartesianVector<RRVector> interfaceVelocity;
    this->findInterfaceVelocity(interfaceVelocity);

    RBVector inflowNodes;
    RRVector inflowFraction;
    this->findInflowNodes(interfaceVelocity,inflowNodes,inflowFraction);

    const RInterfaceModel::Flow flow = { *this->pModel, this->computableElements, this->shapeDerivations, this->nodeVelocity, &interfaceVelocity };
    this->interfaceModel.solve(flow,rTimeSolver.getCurrentTimeStepSize(),inflowNodes,inflowFraction);
    if (this->findSurfaceTension() > 0.0)
    {
        // Inertia of a fluid similar to the other one calms the interface, so its curvature can
        // follow waves faster than under a gas.
        double t = 0.0;
        uint nElements = 0;
        for (uint i=0;i<this->pModel->getNElements();i++)
        {
            if (this->computableElements[i] && R_ELEMENT_TYPE_IS_VOLUME(this->pModel->getElement(i).getType()))
            {
                t += this->elementTemperature[i];
                nElements++;
            }
        }
        t /= double(std::max(nElements,1u));
        const double density1 = RFluidPair::findMaterialValue(this->fluidPair.getDenser(*this->pModel),RMaterialProperty::Density,t);
        const double density2 = RFluidPair::findMaterialValue(this->fluidPair.getLighter(*this->pModel),RMaterialProperty::Density,t);
        this->interfaceModel.findCurvature(flow,0.5 * findDivision(density1,density2),this->nodeCurvature);
    }

    const double volumeScale = std::pow(this->scales.getMetre(),3);
    double totalVolume = 0.0;
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        double volume = 0.0;
        if (this->computableElements[i] && this->pModel->getElement(i).findVolume(this->pModel->getNodes(),volume))
        {
            totalVolume += volume;
        }
    }
    this->fluidVolume[0] = this->interfaceModel.findVolume(flow) / volumeScale;
    this->fluidVolume[1] = totalVolume / volumeScale - this->fluidVolume[0];
}

void RSolverFluid::mixFluids()
{
    const RRVector &nodeFraction = this->interfaceModel.getNodeFraction();
    RRVector sharpFraction;
    RFluidPair::findSharpFraction(*this->pModel,this->computableElements,nodeFraction,sharpFraction);
    const RMaterial &denser = this->fluidPair.getDenser(*this->pModel);
    const RMaterial &lighter = this->fluidPair.getLighter(*this->pModel);

    if (this->taskIteration == 0 || this->meshChanged)
    {
        this->elementUniformGravity = this->elementGravity;
    }

    const double surfaceTension = this->findSurfaceTension();

    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (!this->computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            continue;
        }
        const RR3Vector g(this->elementUniformGravity.x[i],
                          this->elementUniformGravity.y[i],
                          this->elementUniformGravity.z[i]);

        const double t = this->elementTemperature[i];
        const double density1 = RFluidPair::findMaterialValue(denser,RMaterialProperty::Density,t);
        const double density2 = RFluidPair::findMaterialValue(lighter,RMaterialProperty::Density,t);

        // The interface is several elements thick when it moves, but density spread like that
        // slows down its waves, the more the closer densities of the fluids are. Element through
        // which the middle of the interface passes is therefore divided there. Others have only
        // one fluid.
        const double division = findDivision(density1,density2);
        double meanFraction = 0.0;
        double f = 0.0;
        double sum[2] = { 0.0, 0.0 };
        for (uint j=0;j<rElement.size();j++)
        {
            const double distance = RFluidPair::findInterfaceDistance(nodeFraction[rElement.getNodeId(j)]);
            meanFraction += nodeFraction[rElement.getNodeId(j)] / double(rElement.size());
            f += sharpFraction[rElement.getNodeId(j)] / double(rElement.size());
            sum[(distance >= 0.0) ? 0 : 1] += std::fabs(distance);
        }
        // Potential of gravity where the interface crosses lines between nodes.
        double crossing = 0.0;
        uint nCrossings = 0;
        for (uint j=0;j<rElement.size();j++)
        {
            const double distance1 = RFluidPair::findInterfaceDistance(nodeFraction[rElement.getNodeId(j)]);
            for (uint k=0;k<rElement.size();k++)
            {
                const double distance2 = RFluidPair::findInterfaceDistance(nodeFraction[rElement.getNodeId(k)]);
                if (distance1 >= 0.0 && distance2 < 0.0)
                {
                    const RNode &rNode1 = this->pModel->getNode(rElement.getNodeId(j));
                    const RNode &rNode2 = this->pModel->getNode(rElement.getNodeId(k));
                    const double t = distance1 / (distance1 - distance2);
                    crossing += g[0] * ((1.0 - t) * rNode1.getX() + t * rNode2.getX())
                              + g[1] * ((1.0 - t) * rNode1.getY() + t * rNode2.getY())
                              + g[2] * ((1.0 - t) * rNode1.getZ() + t * rNode2.getZ());
                    nCrossings++;
                }
            }
        }
        if (nCrossings > 0)
        {
            f = sum[0] / (sum[0] + sum[1]);
            crossing /= double(nCrossings);
        }
        const double sharpDensity = f * density1 + (1.0 - f) * density2;
        const double meanDensity = meanFraction * density1 + (1.0 - meanFraction) * density2;
        f = division * f + (1.0 - division) * meanFraction;
        this->elementDensity[i] = f * density1 + (1.0 - f) * density2;

        // Layers of both fluids in the element have the same shear stress, what adds up is
        // their deformation. Mean viscosity would slow down flow along the interface.
        const double viscosity1 = RFluidPair::findMaterialValue(denser,RMaterialProperty::DynamicViscosity,t);
        const double viscosity2 = RFluidPair::findMaterialValue(lighter,RMaterialProperty::DynamicViscosity,t);
        const double viscosityWeight = f * viscosity2 + (1.0 - f) * viscosity1;
        this->elementViscosity[i] = (viscosityWeight > 0.0) ? viscosity1 * viscosity2 / viscosityWeight : 0.0;

        // Weight of mean density could not be balanced by pressure, which is linear in
        // the element, and layers at rest would start to move. Weight is therefore the
        // gradient of pressure which a column of the fluid has on nodes. Where the interface
        // passes through, both fluids have zero pressure on it.
        double centre = 0.0;
        for (uint j=0;j<rElement.size();j++)
        {
            const RNode &rNode = this->pModel->getNode(rElement.getNodeId(j));
            centre += (g[0] * rNode.getX() + g[1] * rNode.getY() + g[2] * rNode.getZ()) / double(rElement.size());
        }
        const RRMatrix &B = this->shapeDerivations[i]->getDerivative(0);
        double weight[3] = { 0.0, 0.0, 0.0 };
        for (uint j=0;j<rElement.size();j++)
        {
            const uint nodeID = rElement.getNodeId(j);
            const RNode &rNode = this->pModel->getNode(nodeID);
            const double potential = g[0] * rNode.getX() + g[1] * rNode.getY() + g[2] * rNode.getZ();
            const double nodeDensity = nodeFraction[nodeID] * density1 + (1.0 - nodeFraction[nodeID]) * density2;
            const double sharpNodeDensity = sharpFraction[nodeID] * density1 + (1.0 - sharpFraction[nodeID]) * density2;
            const double meanPressure = 0.5 * (meanDensity + nodeDensity) * (potential - centre);
            const double sharpPressure = (nCrossings > 0) ? sharpNodeDensity * (potential - crossing)
                                                          : 0.5 * (sharpDensity + sharpNodeDensity) * (potential - centre);
            const double pressure = division * sharpPressure + (1.0 - division) * meanPressure;
            for (uint k=0;k<3;k++)
            {
                weight[k] += B[j][k] * pressure;
            }
        }
        if (surfaceTension > 0.0)
        {
            // Pull of the interface spread over its thickness. Pressure balances it exactly
            // where curvature is the same, because volume fraction is linear as pressure is.
            double curvature = 0.0;
            for (uint j=0;j<rElement.size();j++)
            {
                curvature += this->nodeCurvature[rElement.getNodeId(j)] / double(rElement.size());
            }
            for (uint j=0;j<rElement.size();j++)
            {
                const double nodeValue = nodeFraction[rElement.getNodeId(j)];
                const double fraction = division * findThinFraction(nodeValue) + (1.0 - division) * nodeValue;
                for (uint k=0;k<3;k++)
                {
                    weight[k] += surfaceTension * curvature * B[j][k] * fraction;
                }
            }
        }
        this->elementGravity.x[i] = weight[0] / this->elementDensity[i];
        this->elementGravity.y[i] = weight[1] / this->elementDensity[i];
        this->elementGravity.z[i] = weight[2] / this->elementDensity[i];
    }
}

void RSolverFluid::computeDensityHead()
{
    this->nodeDensityHead.resize(this->pModel->getNNodes());
    this->nodeDensityHead.fill(0.0);

    const RRVector &nodeFraction = this->interfaceModel.getNodeFraction();
    RRVector sharpFraction;
    RFluidPair::findSharpFraction(*this->pModel,this->computableElements,nodeFraction,sharpFraction);
    const RMaterial &denser = this->fluidPair.getDenser(*this->pModel);
    const RMaterial &lighter = this->fluidPair.getLighter(*this->pModel);

    for (uint i=0;i<this->pModel->getNSurfaces();i++)
    {
        const RSurface &rSurface = this->pModel->getSurface(i);
        if (!rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_PRESSURE_IMPLICIT) || rSurface.size() == 0)
        {
            continue;
        }
        const double t = this->elementTemperature[rSurface.get(0)];
        const double density1 = RFluidPair::findMaterialValue(denser,RMaterialProperty::Density,t);
        const double density2 = RFluidPair::findMaterialValue(lighter,RMaterialProperty::Density,t);
        const double division = findDivision(density1,density2);

        std::vector<uint> nodes;
        for (uint j=0;j<rSurface.size();j++)
        {
            const RElement &rElement = this->pModel->getElement(rSurface.get(j));
            for (uint k=0;k<rElement.size();k++)
            {
                nodes.push_back(rElement.getNodeId(k));
            }
        }
        std::sort(nodes.begin(),nodes.end());
        nodes.erase(std::unique(nodes.begin(),nodes.end()),nodes.end());
        std::sort(nodes.begin(),nodes.end(),[this](uint a, uint b)
        {
            return this->freePressureNodeHeight[a] < this->freePressureNodeHeight[b];
        });

        // Nodes of the same depth have the same pressure. Density above the opening
        // is the one at its top.
        const double tolerance = 1.0e-6 * this->freePressureNodeHeight[nodes.back()];
        double head = 0.0;
        double lastDepth = 0.0;
        double lastDensity = -1.0;
        double lastSharpDensity = 0.0;
        double lastDistance = 0.0;
        size_t first = 0;
        while (first < nodes.size())
        {
            const double depth = this->freePressureNodeHeight[nodes[first]];
            size_t last = first;
            double density = 0.0;
            double sharpDensity = 0.0;
            double distance = 0.0;
            while (last < nodes.size() && this->freePressureNodeHeight[nodes[last]] <= depth + tolerance)
            {
                const double f = nodeFraction[nodes[last]];
                const double sharp = sharpFraction[nodes[last]];
                density += f * density1 + (1.0 - f) * density2;
                sharpDensity += sharp * density1 + (1.0 - sharp) * density2;
                distance += RFluidPair::findInterfaceDistance(nodeFraction[nodes[last]]);
                last++;
            }
            density /= double(last - first);
            sharpDensity /= double(last - first);
            distance /= double(last - first);
            if (lastDensity < 0.0)
            {
                lastDensity = density;
                lastSharpDensity = sharpDensity;
                lastDistance = distance;
            }
            // Part of the way which is in the fluid of the last nodes.
            const double part = ((distance >= 0.0) != (lastDistance >= 0.0)) ? lastDistance / (lastDistance - distance) : 0.5;
            head += (division * (part * lastSharpDensity + (1.0 - part) * sharpDensity)
                   + (1.0 - division) * 0.5 * (lastDensity + density)) * (depth - lastDepth);
            for (;first<last;first++)
            {
                this->nodeDensityHead[nodes[first]] = head;
            }
            lastDepth = depth;
            lastDensity = density;
            lastSharpDensity = sharpDensity;
            lastDistance = distance;
        }
    }
}

bool RSolverFluid::usesKEpsilonModel() const
{
    return (this->turbulent && this->pModel->getProblemSetup().getFluidSetup().getTurbulenceModel() == R_TURBULENCE_MODEL_K_EPSILON);
}

bool RSolverFluid::computeKEpsilon()
{
    const double turbulenceIntensity = this->pModel->getProblemSetup().getFluidSetup().getTurbulenceIntensity();
    const RKEpsilonModel::Flow flow = { *this->pModel,
                                        this->computableElements,
                                        this->shapeDerivations,
                                        this->wallNodes,
                                        this->nodeWallDistance,
                                        this->elementDensity,
                                        this->elementViscosity,
                                        this->elementTurbulentViscosity,
                                        this->nodeVelocity,
                                        this->streamVelocity };

    const bool empty = this->kEpsilonModel.isEmpty();
    if (empty)
    {
        this->kEpsilonModel.initialize(flow,turbulenceIntensity);
    }
    if (this->taskIteration == 0)
    {
        this->kEpsilonModel.startTimeStep();
    }
    // Turbulence is produced by turbulent viscosity, which the first pass does not
    // have yet.
    if (!empty && this->elementTurbulentViscosity.size() == this->pModel->getNElements())
    {
        this->kEpsilonModel.solve(flow,turbulenceIntensity);
    }
    return !empty;
}

void RSolverFluid::computeTurbulentViscosity()
{
    const uint nn = this->pModel->getNNodes();
    const uint ne = this->pModel->getNElements();

    if (!this->turbulent)
    {
        this->elementTurbulentViscosity.resize(ne);
        this->elementTurbulentViscosity.fill(0.0);
        return;
    }

    const bool useKEpsilon = this->usesKEpsilonModel() && this->computeKEpsilon();
    const double maxWallDistance = RKEpsilonModel::findMaxWallDistance(this->nodeWallDistance);

    // The first pass usually starts from a fluid at rest, which has no turbulent
    // viscosity. Stream velocity is the lower limit then, otherwise the first
    // step is far too long and the iteration does not recover from it. A restarted
    // solution already flows and must not be disturbed.
    const bool firstPass = (this->elementTurbulentViscosity.size() != ne);
    const bool fromRest = (this->firstRun || RRVector::euclideanNorm(this->nodePressure) == 0.0);
    const double minSpeed = (firstPass && fromRest) ? this->streamVelocity : 0.0;
    // Afterwards it follows the velocity field gradually.
    const double share = firstPass ? 1.0 : turbulentViscosityRelaxation;
    if (firstPass)
    {
        this->elementTurbulentViscosity.resize(ne);
        this->elementTurbulentViscosity.fill(0.0);
    }

    this->nodeYPlus.resize(nn);
    this->nodeYPlus.fill(0.0);

    std::vector<uint> nodeCount(nn,0);

    for (uint i=0;i<ne;i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (!this->computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            continue;
        }

        const uint nen = rElement.size();
        const double ro = this->elementDensity[i];
        const double u = this->elementViscosity[i];

        double turbulentViscosity = 0.0;

        // Mean speed and wall distance of the nodes off the wall.
        uint nOff = 0;
        double speed = 0.0;
        double distance = 0.0;
        for (uint j=0;j<nen;j++)
        {
            const uint nodeID = rElement.getNodeId(j);
            if (this->wallNodes[nodeID])
            {
                continue;
            }
            speed += RR3Vector(this->nodeVelocity.x[nodeID],
                               this->nodeVelocity.y[nodeID],
                               this->nodeVelocity.z[nodeID]).length();
            distance += this->nodeWallDistance[nodeID];
            nOff++;
        }

        if (nOff == nen && useKEpsilon)
        {
            turbulentViscosity = this->kEpsilonModel.findTurbulentViscosity(rElement,ro,maxWallDistance);
        }
        else if (nOff == nen)
        {
            // Zero-equation model, also the first estimate of k-epsilon model
            const double v = RR3Vector(this->elementVelocity.x[i],
                                       this->elementVelocity.y[i],
                                       this->elementVelocity.z[i]).length();
            turbulentViscosity = zeroEquationCoefficient * ro * std::max(v,minSpeed) * this->elementWallDistance[i];
        }
        double yPlus = 0.0;
        if (nOff > 0 && nOff < nen && u > 0.0)
        {
            // Wall treatment. Linear elements see the velocity gradient u/y next
            // to the wall, so the viscosity is raised to the value with which
            // this gradient gives the shear stress ro*uTau^2 of the law of the
            // wall: ro*uTau^2*y/u = mu*y+/u+. In the viscous sublayer y+ = u+
            // and nothing is added.
            double uPlus = 0.0;
            RSolverFluid::findWallLaw(ro * std::max(speed / double(nOff),minSpeed) * (distance / double(nOff)) / u,uPlus,yPlus);
            if (uPlus > 0.0)
            {
                turbulentViscosity = u * std::max(yPlus / uPlus - 1.0,0.0);
            }
        }
        this->elementTurbulentViscosity[i] += share * (turbulentViscosity - this->elementTurbulentViscosity[i]);

        if (nOff == nen)
        {
            continue;
        }
        for (uint j=0;j<nen;j++)
        {
            const uint nodeID = rElement.getNodeId(j);
            if (this->wallNodes[nodeID])
            {
                this->nodeYPlus[nodeID] += yPlus;
                nodeCount[nodeID]++;
            }
        }
    }

    for (uint i=0;i<nn;i++)
    {
        if (nodeCount[i] > 0)
        {
            this->nodeYPlus[i] /= double(nodeCount[i]);
        }
    }
}

void RSolverFluid::findWallLaw(double wallReynolds, double &uPlus, double &yPlus)
{
    uPlus = 0.0;
    yPlus = 0.0;
    if (!(wallReynolds > 0.0))
    {
        return;
    }

    // Find root of u+ * y+(u+) = Re. The function is increasing and convex and
    // y+ >= u+, so iterations started from sqrt(Re) descend to the root. The
    // start is limited to keep the exponential finite.
    const double e = std::exp(-wallLawKappa * wallLawB);
    uPlus = std::min(std::sqrt(wallReynolds),100.0);
    for (uint i=0;i<100;i++)
    {
        const double ku = wallLawKappa * uPlus;
        const double expKu = std::exp(ku);
        yPlus = uPlus + e * (expKu - 1.0 - ku - ku*ku/2.0 - ku*ku*ku/6.0);
        const double dyPlus = 1.0 + e * wallLawKappa * (expKu - 1.0 - ku - ku*ku/2.0);
        const double step = (uPlus * yPlus - wallReynolds) / (yPlus + uPlus * dyPlus);
        uPlus -= step;
        if (std::fabs(step) <= 1.0e-10 * uPlus)
        {
            break;
        }
    }
    yPlus = wallReynolds / uPlus;
}

double RSolverFluid::findYPlus(double viscosityRatio)
{
    if (!(viscosityRatio > 1.0))
    {
        return 0.0;
    }

    // The ratio grows with u+, bisection is used.
    const double e = std::exp(-wallLawKappa * wallLawB);
    double lower = 0.0;
    double upper = 100.0;
    for (uint i=0;i<50;i++)
    {
        const double uPlus = 0.5 * (lower + upper);
        const double ku = wallLawKappa * uPlus;
        const double yPlus = uPlus + e * (std::exp(ku) - 1.0 - ku - ku*ku/2.0 - ku*ku*ku/6.0);
        (yPlus > viscosityRatio * uPlus ? upper : lower) = uPlus;
    }
    return viscosityRatio * 0.5 * (lower + upper);
}

double RSolverFluid::limitByTimeStep(double tau, double dt)
{
    if (tau <= 0.0 || dt <= 0.0)
    {
        return tau;
    }
    return 1.0 / std::sqrt(1.0/(tau*tau) + 4.0/(dt*dt));
}

double RSolverFluid::findPressureStabilization(double ro, double u, double velocity, double h, double dt)
{
    // Half of the element Reynolds number separates flow driven by inertia from
    // the one driven by viscosity, which has a limit also in a fluid at rest.
    const double Re = 0.5 * ro * velocity * h / u;
    const double tau = (Re > 3.0) ? 0.5 * h / velocity : ro * h * h * 0.5 * inv6 / u;

    return RSolverFluid::limitByTimeStep(tau,dt);
}

double RSolverFluid::findStabilizationVelocity(double elementVelocity) const
{
    return std::max(elementVelocity,this->streamVelocity);
}

double RSolverFluid::findPseudoTimeDamping() const
{
    // Time step damps a transient analysis and turbulent viscosity a turbulent
    // flow. The Jacobian check compares the matrix without damping.
    if (this->turbulent ||
        this->pModel->getTimeSolver().getEnabled() ||
        (RSolverFluid::verifyJacobianRequested && !this->jacobianVerified))
    {
        return 0.0;
    }
    if (this->taskIteration == 0 || !(this->residualMax > 0.0))
    {
        return 1.0 / RSolverFluid::pseudoCourantNumber;
    }
    return (this->residual / this->residualMax) / RSolverFluid::pseudoCourantNumber;
}

void RSolverFluid::computeElement(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidMatrixContainer> &matrixManager)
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

void RSolverFluid::computeElementGeneral(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidMatrixContainer> &matrixManager)
{
    bool unsteady = (this->pModel->getTimeSolver().getEnabled());

    const RElement &element = this->pModel->getElement(elementID);
    uint nen = element.size();
    uint nInp = RElement::getNIntegrationPoints(element.getType());

    double ro = this->elementDensity[elementID];
    double invro = 1.0 / ro;
    const double ut = this->elementTurbulentViscosity[elementID];
    const double u = this->elementViscosity[elementID] + ut;

    Ae.fill(0.0);
    be.fill(0.0);

    FluidMatrixContainer &matrixCotainer = matrixManager.getMatricies(element.getType());
    matrixCotainer.clear();

    // Element level matricies
    RRMatrix &me = matrixCotainer.me;
    RRMatrix &ce = matrixCotainer.ce;
    RRMatrix &ke = matrixCotainer.ke;
    RRMatrix &ge = matrixCotainer.ge;
    RRMatrix &geT = matrixCotainer.geT;
    RRMatrix &cpe = matrixCotainer.cpe;
    RRMatrix &cte = matrixCotainer.cte;
    RRMatrix &ctpe = matrixCotainer.ctpe;
    RRMatrix &kte = matrixCotainer.kte;
    RRMatrix &ktpe = matrixCotainer.ktpe;
    RRMatrix &ktppe = matrixCotainer.ktppe;
    RRMatrix &yte = matrixCotainer.yte;
    RRMatrix &bte = matrixCotainer.bte;
    RRMatrix &ye = matrixCotainer.ye;
    RRMatrix &ype = matrixCotainer.ype;
    RRMatrix &the = matrixCotainer.the;
    RRMatrix &epe = matrixCotainer.epe;

    // Element level vectors
    RRVector &fv = matrixCotainer.fv;
    RRVector &ftv = matrixCotainer.ftv;
    RRVector &etv = matrixCotainer.etv;
    RRVector &mv = matrixCotainer.mv;
    RRVector &cv = matrixCotainer.cv;
    RRVector &kv = matrixCotainer.kv;
    RRVector &gv = matrixCotainer.gv;
    RRVector &gvT = matrixCotainer.gvT;
    RRVector &ctv = matrixCotainer.ctv;
    RRVector &ktv = matrixCotainer.ktv;
    RRVector &ytv = matrixCotainer.ytv;
    RRVector &btv = matrixCotainer.btv;
    RRVector &yv = matrixCotainer.yv;
    RRVector &thv = matrixCotainer.thv;
    RRVector &ev = matrixCotainer.ev;

    // Element level equations
    RRMatrix &Ae11 = matrixCotainer.Ae11;
    RRMatrix &Ae12 = matrixCotainer.Ae12;
    RRMatrix &Ae21 = matrixCotainer.Ae21;
    RRMatrix &Ae22 = matrixCotainer.Ae22;
    RRVector &be1 = matrixCotainer.be1;
    RRVector &be2 = matrixCotainer.be2;

    // The residual is always taken at the end of the time step. The matrix follows it
    // whichever time march approximation is selected, otherwise it would have only
    // a part of the stiffness and the iteration would converge slowly or not at all.
    double dt = this->pModel->getTimeSolver().getCurrentTimeStepSize();

    // Element level input -------------------------------------------
    RR3Vector ve(this->elementVelocity.x[elementID],
                 this->elementVelocity.y[elementID],
                 this->elementVelocity.z[elementID]);
    // Reuse thread-local vectors from matrixContainer
    RRVector &ax = matrixCotainer.ax;
    RRVector &ay = matrixCotainer.ay;
    RRVector &az = matrixCotainer.az;
    for (uint i=0;i<nen;i++)
    {
        ax[i] = this->nodeAcceleration.x[element.getNodeId(i)];
        ay[i] = this->nodeAcceleration.y[element.getNodeId(i)];
        az[i] = this->nodeAcceleration.z[element.getNodeId(i)];
    }
    RR3Vector g(this->elementGravity.x[elementID],
                this->elementGravity.y[elementID],
                this->elementGravity.z[elementID]);
    double p = this->elementPressure[elementID];
    // Element level velocity magnitude and direction, which set the
    // stabilisation parameters and the element length below. Both follow the
    // field being solved. They used to be taken from the velocity of the
    // previous time step, which is the same thing in a steady-state run but in a
    // transient one is the field the step started from, held fixed across every
    // pass of that step - so the stabilisation lagged behind the flow it was
    // meant to stabilise.
    // While the Jacobian check perturbs the field they are held where they
    // were, so that the difference it measures covers only the terms the
    // assembled matrix actually carries - see verifyJacobian().
    double mvh;
    RR3Vector s;
    if (this->freezeStabilization)
    {
        mvh = this->frozenMvh[elementID];
        s = this->frozenS[elementID];
    }
    else
    {
        mvh = ve.length();
        s = ve;
        s.normalize();
    }
    double invmvh = 1.0 / mvh;

    // Reuse thread-local vdiv vector
    RRVector &vdiv = matrixCotainer.vdiv;

    for (uint intPoint=0;intPoint<nInp;intPoint++)
    {
        const RElementShapeFunction &shapeFunc = RElement::getShapeFunction(element.getType(),intPoint);
        const RRVector &N = shapeFunc.getN();
        const RRMatrix &B = this->shapeDerivations[elementID]->getDerivative(intPoint);
        double detJ = this->shapeDerivations[elementID]->getJacobian(intPoint);

        double integValue = detJ * shapeFunc.getW();

        // velocity divergence
        vdiv.fill(0.0);
        // partial derivatives
        RR3Vector vex(0.0,0.0,0.0), vey(0.0,0.0,0.0), vez(0.0,0.0,0.0);
        double px = 0.0, py = 0.0, pz = 0.0;
        // acceleration
        RR3Vector a(0.0,0.0,0.0);
        // element length scale
        double h = 0.0;
        double hn = this->elementScales[elementID];

        for (uint m=0;m<nen;m++)
        {
            vdiv[m] += ve[0] * B[m][0] + ve[1] * B[m][1] + ve[2] * B[m][2];

            a[0] += N[m] * ax[m];
            a[1] += N[m] * ay[m];
            a[2] += N[m] * az[m];

            vex[0] += B[m][0] * this->nodeVelocity.x[element.getNodeId(m)];
            vex[1] += B[m][0] * this->nodeVelocity.y[element.getNodeId(m)];
            vex[2] += B[m][0] * this->nodeVelocity.z[element.getNodeId(m)];

            vey[0] += B[m][1] * this->nodeVelocity.x[element.getNodeId(m)];
            vey[1] += B[m][1] * this->nodeVelocity.y[element.getNodeId(m)];
            vey[2] += B[m][1] * this->nodeVelocity.z[element.getNodeId(m)];

            vez[0] += B[m][2] * this->nodeVelocity.x[element.getNodeId(m)];
            vez[1] += B[m][2] * this->nodeVelocity.y[element.getNodeId(m)];
            vez[2] += B[m][2] * this->nodeVelocity.z[element.getNodeId(m)];

            px += B[m][0] * this->nodePressure[element.getNodeId(m)];
            py += B[m][1] * this->nodePressure[element.getNodeId(m)];
            pz += B[m][2] * this->nodePressure[element.getNodeId(m)];

            h += std::fabs(s[0]*B[m][0] + s[1]*B[m][1] + s[2]*B[m][2]);
        }
        if (h != 0.0)
        {
            h = 2.0/h;
        }
        // Reynolds numbers
        double roD2u = 0.5 * ro / u;
        double Re = roD2u * mvh * h;

        // SUPG stabilization parameter
        double Tsupg = 0.0;
        if (mvh > 0.0)
        {
            if (Re > 0.0 && Re <= 3.0)
            {
                Tsupg = h * Re *invmvh * inv6;
            }
            else
            {
                Tsupg = h * invmvh * 0.5;
            }
        }

        if (unsteady)
        {
            Tsupg = RSolverFluid::limitByTimeStep(Tsupg,dt);
        }

        // PSPG stabilization parameter
        const double Tpspg = RSolverFluid::findPressureStabilization(ro,u,this->findStabilizationVelocity(mvh),hn,unsteady ? dt : 0.0);

        // LSIC stabilization parameter
        double Tlsic = mvh*h * 0.5;

        // Part of the matrix only, see findPseudoTimeDamping().
        const double pseudoMass = this->pseudoTimeDamping * ro * this->findStabilizationVelocity(mvh) / hn;

        double value = 0.0;
        for (uint m=0;m<nen;m++)
        {
            uint64_t m3 = m*3;
            for (uint n=0;n<nen;n++)
            {
                uint64_t n3 = n*3;

                double B00 = B[m][0]*B[n][0];
                double B01 = B[m][0]*B[n][1];
                double B02 = B[m][0]*B[n][2];
                double B10 = B[m][1]*B[n][0];
                double B11 = B[m][1]*B[n][1];
                double B12 = B[m][1]*B[n][2];
                double B20 = B[m][2]*B[n][0];
                double B21 = B[m][2]*B[n][1];
                double B22 = B[m][2]*B[n][2];

                // m matrix
                if (unsteady)
                {
                    value = ro * N[m]*N[n];
                    me[m3+0][m3+0] = value;
                    me[m3+1][m3+1] = value;
                    me[m3+2][m3+2] = value;
                }
                // c matrix
                value = ro * N[m] * vdiv[n];
                ce[m3+0][n3+0] = value;
                ce[m3+1][n3+1] = value;
                ce[m3+2][n3+2] = value;
                // k matrix
                value = u;
                double tmpValue = B00 + B11 + B22;
                ke[m3+0][n3+0] = value * (tmpValue + B00);
                ke[m3+1][n3+0] = value * (           B01);
                ke[m3+2][n3+0] = value * (           B02);
                ke[m3+0][n3+1] = value * (           B10);
                ke[m3+1][n3+1] = value * (tmpValue + B11);
                ke[m3+2][n3+1] = value * (           B12);
                ke[m3+0][n3+2] = value * (           B20);
                ke[m3+1][n3+2] = value * (           B21);
                ke[m3+2][n3+2] = value * (tmpValue + B22);
                // g matrix
                ge[m3+0][n] = B[m][0] * N[n];
                ge[m3+1][n] = B[m][1] * N[n];
                ge[m3+2][n] = B[m][2] * N[n];
                // gT matrix
                geT[n][m3+0] = ge[m3+0][n];
                geT[n][m3+1] = ge[m3+1][n];
                geT[n][m3+2] = ge[m3+2][n];
                // c+ matrix
                value = ro * N[m] * N[n];
                cpe[m3+0][n3+0] = value * vex[0];
                cpe[m3+0][n3+1] = value * vey[0];
                cpe[m3+0][n3+2] = value * vez[0];
                cpe[m3+1][n3+0] = value * vex[1];
                cpe[m3+1][n3+1] = value * vey[1];
                cpe[m3+1][n3+2] = value * vez[1];
                cpe[m3+2][n3+0] = value * vex[2];
                cpe[m3+2][n3+1] = value * vey[2];
                cpe[m3+2][n3+2] = value * vez[2];
                // c~ matrix
                if (unsteady)
                {
                    value = Tsupg * ro * vdiv[m] * N[n];
                    cte[m3+0][n3+0] = value;
                    cte[m3+1][n3+1] = value;
                    cte[m3+2][n3+2] = value;
                }
                // c~+ matrix
                if (unsteady)
                {
                    value = Tsupg * ro * N[n];
                    ctpe[m3+0][n3+0] = value * B[m][0] * ax[n];
                    ctpe[m3+1][n3+0] = value * B[m][0] * ay[n];
                    ctpe[m3+2][n3+0] = value * B[m][0] * az[n];
                    ctpe[m3+0][n3+1] = value * B[m][1] * ax[n];
                    ctpe[m3+1][n3+1] = value * B[m][1] * ay[n];
                    ctpe[m3+2][n3+1] = value * B[m][1] * az[n];
                    ctpe[m3+0][n3+2] = value * B[m][2] * ax[n];
                    ctpe[m3+1][n3+2] = value * B[m][2] * ay[n];
                    ctpe[m3+2][n3+2] = value * B[m][2] * az[n];
                }
                // k~ matrix
                value = Tsupg * ro * vdiv[m] * vdiv[n];
                kte[m3+0][n3+0] = value;
                kte[m3+1][n3+1] = value;
                kte[m3+2][n3+2] = value;
                // k~+ matrix
                value = Tsupg * ro * vdiv[m] * N[n];
                ktpe[m3+0][n3+0] = value * vex[0];
                ktpe[m3+0][n3+1] = value * vey[0];
                ktpe[m3+0][n3+2] = value * vez[0];
                ktpe[m3+1][n3+0] = value * vex[1];
                ktpe[m3+1][n3+1] = value * vey[1];
                ktpe[m3+1][n3+2] = value * vez[1];
                ktpe[m3+2][n3+0] = value * vex[2];
                ktpe[m3+2][n3+1] = value * vey[2];
                ktpe[m3+2][n3+2] = value * vez[2];
                // k~++ matrix
                value = Tsupg * ro * N[n];
                ktppe[m3+0][n3+0] = value * B[m][0] * (ve[0]*vex[0] + ve[1]*vey[0] + ve[2]*vez[0]);
                ktppe[m3+0][n3+1] = value * B[m][1] * (ve[0]*vex[0] + ve[1]*vey[0] + ve[2]*vez[0]);
                ktppe[m3+0][n3+2] = value * B[m][2] * (ve[0]*vex[0] + ve[1]*vey[0] + ve[2]*vez[0]);

                ktppe[m3+1][n3+0] = value * B[m][0] * (ve[0]*vex[1] + ve[1]*vey[1] + ve[2]*vez[1]);
                ktppe[m3+1][n3+1] = value * B[m][1] * (ve[0]*vex[1] + ve[1]*vey[1] + ve[2]*vez[1]);
                ktppe[m3+1][n3+2] = value * B[m][2] * (ve[0]*vex[1] + ve[1]*vey[1] + ve[2]*vez[1]);

                ktppe[m3+2][n3+0] = value * B[m][0] * (ve[0]*vex[2] + ve[1]*vey[2] + ve[2]*vez[2]);
                ktppe[m3+2][n3+1] = value * B[m][1] * (ve[0]*vex[2] + ve[1]*vey[2] + ve[2]*vez[2]);
                ktppe[m3+2][n3+2] = value * B[m][2] * (ve[0]*vex[2] + ve[1]*vey[2] + ve[2]*vez[2]);
                // y~ matrix
                value = Tsupg * vdiv[m];
                yte[m3+0][n] = value * B[n][0];
                yte[m3+1][n] = value * B[n][1];
                yte[m3+2][n] = value * B[n][2];
                // y~+ matrix, change of the weighting of the pressure gradient with
                // velocity, is left out. In nearly still turbulent flow it
                // made the iteration unstable together with turbulent
                // viscosity, which follows the velocity with a delay. The
                // solution does not depend on it.
                // B matrix
                value = Tpspg * N[n];
                bte[m][n3+0] = value * B[m][0];
                bte[m][n3+1] = value * B[m][1];
                bte[m][n3+2] = value * B[m][2];
                // y matrix
                value = Tpspg * vdiv[n];
                ye[m][n3+0] = value * B[m][0];
                ye[m][n3+1] = value * B[m][1];
                ye[m][n3+2] = value * B[m][2];
                // y+ matrix
                value = Tpspg * N[n];
                ype[m][n3+0] = value * (B[m][0]*vex[0] + B[m][1]*vex[1] + B[m][2]*vex[2]);
                ype[m][n3+1] = value * (B[m][0]*vey[0] + B[m][1]*vey[1] + B[m][2]*vey[2]);
                ype[m][n3+2] = value * (B[m][0]*vez[0] + B[m][1]*vez[1] + B[m][2]*vez[2]);
                // 0 matrix
                the[m][n] = Tpspg * ((B00 + B11 + B22) * invro);
                // ep matrix
                value = Tlsic * ro;
                epe[m3+0][n3+0] = B00 * value;
                epe[m3+0][n3+1] = B01 * value;
                epe[m3+0][n3+2] = B02 * value;
                epe[m3+1][n3+0] = B10 * value;
                epe[m3+1][n3+1] = B11 * value;
                epe[m3+1][n3+2] = B12 * value;
                epe[m3+2][n3+0] = B20 * value;
                epe[m3+2][n3+1] = B21 * value;
                epe[m3+2][n3+2] = B22 * value;
            }
            // m vector
            value = N[m] * ro;
            if (unsteady)
            {
                mv[m3+0] = value * a[0];
                mv[m3+1] = value * a[1];
                mv[m3+2] = value * a[2];
            }
            // c vector
            cv[m3+0] = value * (ve[0]*vex[0] + ve[1]*vey[0] + ve[2]*vez[0]);
            cv[m3+1] = value * (ve[0]*vex[1] + ve[1]*vey[1] + ve[2]*vez[1]);
            cv[m3+2] = value * (ve[0]*vex[2] + ve[1]*vey[2] + ve[2]*vez[2]);
            // k vector
            kv[m3+0] = u * (  B[m][0]*vex[0] + B[m][1]*vey[0] + B[m][2]*vez[0]
                            + B[m][0]*vex[0] + B[m][1]*vex[1] + B[m][2]*vex[2]);
            kv[m3+1] = u * (  B[m][0]*vex[1] + B[m][1]*vey[1] + B[m][2]*vez[1]
                            + B[m][0]*vey[0] + B[m][1]*vey[1] + B[m][2]*vey[2]);
            kv[m3+2] = u * (  B[m][0]*vex[2] + B[m][1]*vey[2] + B[m][2]*vez[2]
                            + B[m][0]*vez[0] + B[m][1]*vez[1] + B[m][2]*vez[2]);
            // g vector
            gv[m3+0] = B[m][0] * p;
            gv[m3+1] = B[m][1] * p;
            gv[m3+2] = B[m][2] * p;
            // gT vector
            gvT[m] = N[m] * (vex[0] + vey[1] + vez[2]);
            // c~ vector
            value = Tsupg * vdiv[m];
            if (unsteady)
            {
                ctv[m3+0] = value * ro * a[0];
                ctv[m3+1] = value * ro * a[1];
                ctv[m3+2] = value * ro * a[2];
            }
            // k~ vector
            ktv[m3+0] = value * ro * (ve[0]*vex[0] + ve[1]*vey[0] + ve[2]*vez[0]);
            ktv[m3+1] = value * ro * (ve[0]*vex[1] + ve[1]*vey[1] + ve[2]*vez[1]);
            ktv[m3+2] = value * ro * (ve[0]*vex[2] + ve[1]*vey[2] + ve[2]*vez[2]);
            // y~ vector
            ytv[m3+0] = value * px;
            ytv[m3+1] = value * py;
            ytv[m3+2] = value * pz;
            // B vector
            if (unsteady)
            {
                btv[m] = Tpspg * (B[m][0]*a[0] + B[m][1]*a[1] + B[m][2]*a[2]);
            }
            // y vector
            yv[m] = Tpspg * (  B[m][0] * (ve[0]*vex[0] + ve[1]*vey[0] + ve[2]*vez[0])
                             + B[m][1] * (ve[0]*vex[1] + ve[1]*vey[1] + ve[2]*vez[1])
                             + B[m][2] * (ve[0]*vex[2] + ve[1]*vey[2] + ve[2]*vez[2]));
            // 0 vector
            thv[m] = Tpspg * ((B[m][0]*px + B[m][1]*py + B[m][2]*pz) * invro);
            // e vector
            value = Tlsic * ro * (vex[0] + vey[1] + vez[2]);
            ev[m3+0] = value * B[m][0];
            ev[m3+1] = value * B[m][1];
            ev[m3+2] = value * B[m][2];
            // f vector
            value = ro * N[m];
            fv[m3+0] = value * g[0];
            fv[m3+1] = value * g[1];
            fv[m3+2] = value * g[2];
            // f~ vector
            value = Tsupg * ro * vdiv[m];
            ftv[m3+0] = value * g[0];
            ftv[m3+1] = value * g[1];
            ftv[m3+2] = value * g[2];
            // e~ vector
            etv[m] = Tpspg * (B[m][0]*g[0] + B[m][1]*g[1] + B[m][2]*g[2]);
        }

        // Assembly element level matrixes
        for (uint m=0;m<nen*3;m++)
        {
            for (uint n=0;n<nen*3;n++)
            {
                if (unsteady)
                {
                    Ae11[m][n] = me[m][n] + cte[m][n]
                               + dt * (
                                              ce[m][n]    + cpe[m][n]
                                            + ctpe[m][n]  + ke[m][n]
                                            + kte[m][n]   + ktpe[m][n]
                                            + ktppe[m][n] )
                               + dt * epe[m][n];
                }
                else
                {
                    Ae11[m][n] = ce[m][n]    + cpe[m][n]
                               + ke[m][n]
                               + kte[m][n]   + ktpe[m][n]
                               + ktppe[m][n]
                               + epe[m][n];
                }
            }
            for (uint n=0;n<nen;n++)
            {
                if (unsteady)
                {
                    Ae12[m][n] = -dt * (ge[m][n] - yte[m][n]);
                    Ae21[n][m] = bte[n][m]
                               + dt * geT[n][m]
                               + dt * (ye[n][m] + ype[n][m]);
                }
                else
                {
                    Ae12[m][n] = -ge[m][n] + yte[m][n];
                    Ae21[n][m] =  geT[n][m] + ye[n][m] + ype[n][m];
                }
            }
            if (unsteady)
            {
                be1[m] = dt * (fv[m] + ftv[m] - (  mv[m]  + ctv[m]
                                                 + cv[m]  + kv[m]
                                                 - gv[m]  + ktv[m]
                                                 + ytv[m] + ev[m]) );
            }
            else
            {
                be1[m] = fv[m] + ftv[m] - (  cv[m]  + kv[m]
                                           - gv[m]  + ktv[m]
                                           + ytv[m] + ev[m]);
            }

            for (uint k=0;k<nen;k++)
            {
                for (uint l=0;l<nen;l++)
                {
                    if (unsteady)
                    {
                        Ae22[k][l] = dt * the[k][l];
                    }
                    else
                    {
                        Ae22[k][l] = the[k][l];
                    }
                }
                if (unsteady)
                {
                    be2[k] = dt * (etv[k] - (  btv[k] + gvT[k]
                                             + yv[k] + thv[k]) );
                }
                else
                {
                    be2[k] = etv[k] - (gvT[k] + yv[k] + thv[k]);
                }
            }
        }

        for (uint m=0;m<nen;m++)
        {
            uint64_t m3 = m*3;
            uint64_t m4 = m*4;
            for (uint n=0;n<nen;n++)
            {
                uint64_t n3 = n*3;
                uint64_t n4 = n*4;

                Ae[m4+0][n4+0] += Ae11[m3+0][n3+0] * integValue;
                Ae[m4+0][n4+1] += Ae11[m3+0][n3+1] * integValue;
                Ae[m4+0][n4+2] += Ae11[m3+0][n3+2] * integValue;
                Ae[m4+1][n4+0] += Ae11[m3+1][n3+0] * integValue;
                Ae[m4+1][n4+1] += Ae11[m3+1][n3+1] * integValue;
                Ae[m4+1][n4+2] += Ae11[m3+1][n3+2] * integValue;
                Ae[m4+2][n4+0] += Ae11[m3+2][n3+0] * integValue;
                Ae[m4+2][n4+1] += Ae11[m3+2][n3+1] * integValue;
                Ae[m4+2][n4+2] += Ae11[m3+2][n3+2] * integValue;

                Ae[m4+0][n4+3] += Ae12[m3+0][n] * integValue;
                Ae[m4+1][n4+3] += Ae12[m3+1][n] * integValue;
                Ae[m4+2][n4+3] += Ae12[m3+2][n] * integValue;

                Ae[m4+3][n4+0] += Ae21[m][n3+0] * integValue;
                Ae[m4+3][n4+1] += Ae21[m][n3+1] * integValue;
                Ae[m4+3][n4+2] += Ae21[m][n3+2] * integValue;

                Ae[m4+3][n4+3] += Ae22[m][n] * integValue;
            }
            Ae[m4+0][m4+0] += N[m] * pseudoMass * integValue;
            Ae[m4+1][m4+1] += N[m] * pseudoMass * integValue;
            Ae[m4+2][m4+2] += N[m] * pseudoMass * integValue;

            be[m4+0] += be1[m3+0] * integValue;
            be[m4+1] += be1[m3+1] * integValue;
            be[m4+2] += be1[m3+2] * integValue;

            be[m4+3] += be2[m] * integValue;
        }
    }
}

void RSolverFluid::computeElementConstantDerivative(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidMatrixContainer> &matrixManager)
{
    bool unsteady = (this->pModel->getTimeSolver().getEnabled());

    const RElement &element = this->pModel->getElement(elementID);
    uint nen = element.size();

    double ro = this->elementDensity[elementID];
    double invro = 1.0 / ro;
    const double ut = this->elementTurbulentViscosity[elementID];
    const double u = this->elementViscosity[elementID] + ut;

    Ae.fill(0.0);
    be.fill(0.0);

    FluidMatrixContainer &matrixCotainer = matrixManager.getMatricies(element.getType());

    // The residual is always taken at the end of the time step. The matrix follows it
    // whichever time march approximation is selected, otherwise it would have only
    // a part of the stiffness and the iteration would converge slowly or not at all.
    double dt = this->pModel->getTimeSolver().getCurrentTimeStepSize();

    // Element level input -------------------------------------------
    RR3Vector ve(this->elementVelocity.x[elementID],
                 this->elementVelocity.y[elementID],
                 this->elementVelocity.z[elementID]);
    // Reuse thread-local vectors from matrixContainer
    RRVector &ax = matrixCotainer.ax;
    RRVector &ay = matrixCotainer.ay;
    RRVector &az = matrixCotainer.az;
    for (uint i=0;i<nen;i++)
    {
        ax[i] = this->nodeAcceleration.x[element.getNodeId(i)];
        ay[i] = this->nodeAcceleration.y[element.getNodeId(i)];
        az[i] = this->nodeAcceleration.z[element.getNodeId(i)];
    }

    RR3Vector g(this->elementGravity.x[elementID],
                this->elementGravity.y[elementID],
                this->elementGravity.z[elementID]);
    double p = this->elementPressure[elementID];
    // Element level velocity magnitude and direction, which set the
    // stabilisation parameters and the element length below. Both follow the
    // field being solved. They used to be taken from the velocity of the
    // previous time step, which is the same thing in a steady-state run but in a
    // transient one is the field the step started from, held fixed across every
    // pass of that step - so the stabilisation lagged behind the flow it was
    // meant to stabilise.
    // While the Jacobian check perturbs the field they are held where they
    // were, so that the difference it measures covers only the terms the
    // assembled matrix actually carries - see verifyJacobian().
    double mvh;
    RR3Vector s;
    if (this->freezeStabilization)
    {
        mvh = this->frozenMvh[elementID];
        s = this->frozenS[elementID];
    }
    else
    {
        mvh = ve.length();
        s = ve;
        s.normalize();
    }
    double invmvh = 1.0 / mvh;

    const RRVector &iN = RElement::getMassVector(element.getType());
    const RRMatrix &iNiN = RElement::getMassMatrix(element.getType());
    double wt = RElement::getTotalWeightFactor(element.getType());
    const RRMatrix &B = this->shapeDerivations[elementID]->getDerivative(0);

    // Reuse thread-local vdiv vector
    RRVector &vdiv = matrixCotainer.vdiv;
    vdiv.fill(0.0);
    // partial derivatives
    RR3Vector vex(0.0,0.0,0.0), vey(0.0,0.0,0.0), vez(0.0,0.0,0.0);
    double px = 0.0, py = 0.0, pz = 0.0;
    // element length scale
    double h = 0.0;
    double hn = this->elementScales[elementID];

    for (uint m=0;m<nen;m++)
    {
        vdiv[m] += ve[0] * B[m][0] + ve[1] * B[m][1] + ve[2] * B[m][2];

        vex[0] += B[m][0] * this->nodeVelocity.x[element.getNodeId(m)];
        vex[1] += B[m][0] * this->nodeVelocity.y[element.getNodeId(m)];
        vex[2] += B[m][0] * this->nodeVelocity.z[element.getNodeId(m)];

        vey[0] += B[m][1] * this->nodeVelocity.x[element.getNodeId(m)];
        vey[1] += B[m][1] * this->nodeVelocity.y[element.getNodeId(m)];
        vey[2] += B[m][1] * this->nodeVelocity.z[element.getNodeId(m)];

        vez[0] += B[m][2] * this->nodeVelocity.x[element.getNodeId(m)];
        vez[1] += B[m][2] * this->nodeVelocity.y[element.getNodeId(m)];
        vez[2] += B[m][2] * this->nodeVelocity.z[element.getNodeId(m)];

        px += B[m][0] * this->nodePressure[element.getNodeId(m)];
        py += B[m][1] * this->nodePressure[element.getNodeId(m)];
        pz += B[m][2] * this->nodePressure[element.getNodeId(m)];

        h += std::fabs(s[0]*B[m][0] + s[1]*B[m][1] + s[2]*B[m][2]);
    }
    if (h != 0.0)
    {
        h = 2.0/h;
    }
    // Reynolds numbers
    double roD2u = 0.5 * ro / u;
    double Re = roD2u * mvh * h;

    // SUPG stabilization parameter
    double Tsupg = 0.0;
    if (mvh > 0.0)
    {
        if (Re > 0.0 && Re <= 3.0)
        {
            Tsupg = h * Re * invmvh * inv6;
        }
        else
        {
            Tsupg = h * invmvh * 0.5;
        }
    }

    if (unsteady)
    {
        Tsupg = RSolverFluid::limitByTimeStep(Tsupg,dt);
    }

    // PSPG stabilization parameter
    const double Tpspg = RSolverFluid::findPressureStabilization(ro,u,this->findStabilizationVelocity(mvh),hn,unsteady ? dt : 0.0);

    // LSIC stabilization parameter
    double Tlsic = mvh*h * 0.5;

    const double veVex0 = ve[0]*vex[0] + ve[1]*vey[0] + ve[2]*vez[0];
    const double veVex1 = ve[0]*vex[1] + ve[1]*vey[1] + ve[2]*vez[1];
    const double veVex2 = ve[0]*vex[2] + ve[1]*vey[2] + ve[2]*vez[2];
    const double divV = vex[0] + vey[1] + vez[2];
    // Part of the matrix only, see findPseudoTimeDamping().
    const double pseudoMass = this->pseudoTimeDamping * ro * this->findStabilizationVelocity(mvh) / hn;
    // Acceleration integrated over the element.
    RR3Vector ae(0.0,0.0,0.0);
    if (unsteady)
    {
        for (uint n=0;n<nen;n++)
        {
            ae[0] += iN[n] * ax[n];
            ae[1] += iN[n] * ay[n];
            ae[2] += iN[n] * az[n];
        }
    }

    for (uint m=0;m<nen;m++)
    {
        uint64_t m4 = m*4;
        const double Bm0 = B[m][0];
        const double Bm1 = B[m][1];
        const double Bm2 = B[m][2];
        const double iNm = iN[m];
        const double vdivm = vdiv[m];

        for (uint n=0;n<nen;n++)
        {
            uint64_t n4 = n*4;
            const double Bn0 = B[n][0];
            const double Bn1 = B[n][1];
            const double Bn2 = B[n][2];
            const double iNn = iN[n];
            const double iNiNmn = iNiN[m][n];

            const double B00 = Bm0*Bn0;
            const double B01 = Bm0*Bn1;
            const double B02 = Bm0*Bn2;
            const double B10 = Bm1*Bn0;
            const double B11 = Bm1*Bn1;
            const double B12 = Bm1*Bn2;
            const double B20 = Bm2*Bn0;
            const double B21 = Bm2*Bn1;
            const double B22 = Bm2*Bn2;
            const double tmpValue = B00 + B11 + B22;

            double a00 = 0.0;
            double a01 = 0.0;
            double a02 = 0.0;
            double a10 = 0.0;
            double a11 = 0.0;
            double a12 = 0.0;
            double a20 = 0.0;
            double a21 = 0.0;
            double a22 = 0.0;

            if (m == n)
            {
                a00 = a11 = a22 = iNm * pseudoMass;
            }

            if (unsteady)
            {
                const double mass = ro * iNiNmn;
                const double ctilde = Tsupg * ro * vdivm * iNn;
                const double ctpeScale = Tsupg * ro * iNn;
                a00 += mass + ctilde + dt * (ctpeScale * Bm0 * ax[n]);
                a10 +=                     dt * (ctpeScale * Bm0 * ay[n]);
                a20 +=                     dt * (ctpeScale * Bm0 * az[n]);
                a01 +=                     dt * (ctpeScale * Bm1 * ax[n]);
                a11 += mass + ctilde + dt * (ctpeScale * Bm1 * ay[n]);
                a21 +=                     dt * (ctpeScale * Bm1 * az[n]);
                a02 +=                     dt * (ctpeScale * Bm2 * ax[n]);
                a12 +=                     dt * (ctpeScale * Bm2 * ay[n]);
                a22 += mass + ctilde + dt * (ctpeScale * Bm2 * az[n]);
            }

            const double ce = ro * iNm * vdiv[n];
            a00 += unsteady ? dt * ce : ce;
            a11 += unsteady ? dt * ce : ce;
            a22 += unsteady ? dt * ce : ce;

            const double kScale = u * wt;
            const double k00 = kScale * (tmpValue + B00);
            const double k10 = kScale * B01;
            const double k20 = kScale * B02;
            const double k01 = kScale * B10;
            const double k11 = kScale * (tmpValue + B11);
            const double k21 = kScale * B12;
            const double k02 = kScale * B20;
            const double k12 = kScale * B21;
            const double k22 = kScale * (tmpValue + B22);

            const double cpeScale = ro * iNiNmn;
            const double cpe00 = cpeScale * vex[0];
            const double cpe01 = cpeScale * vey[0];
            const double cpe02 = cpeScale * vez[0];
            const double cpe10 = cpeScale * vex[1];
            const double cpe11 = cpeScale * vey[1];
            const double cpe12 = cpeScale * vez[1];
            const double cpe20 = cpeScale * vex[2];
            const double cpe21 = cpeScale * vey[2];
            const double cpe22 = cpeScale * vez[2];

            const double kte = Tsupg * ro * vdivm * vdiv[n] * wt;
            const double ktpeScale = Tsupg * ro * vdivm * iNn;
            const double ktppeScale = Tsupg * ro * iNn;
            // Change of the weighting of the pressure gradient is left out, see
            // y~+ matrix in computeElementGeneral().
            const double epeScale = Tlsic * ro * wt;

            const double steady00 = cpe00 + k00 + kte + ktpeScale * vex[0] + ktppeScale * Bm0 * veVex0 + B00 * epeScale;
            const double steady01 = cpe01 + k01       + ktpeScale * vey[0] + ktppeScale * Bm1 * veVex0 + B01 * epeScale;
            const double steady02 = cpe02 + k02       + ktpeScale * vez[0] + ktppeScale * Bm2 * veVex0 + B02 * epeScale;
            const double steady10 = cpe10 + k10       + ktpeScale * vex[1] + ktppeScale * Bm0 * veVex1 + B10 * epeScale;
            const double steady11 = cpe11 + k11 + kte + ktpeScale * vey[1] + ktppeScale * Bm1 * veVex1 + B11 * epeScale;
            const double steady12 = cpe12 + k12       + ktpeScale * vez[1] + ktppeScale * Bm2 * veVex1 + B12 * epeScale;
            const double steady20 = cpe20 + k20       + ktpeScale * vex[2] + ktppeScale * Bm0 * veVex2 + B20 * epeScale;
            const double steady21 = cpe21 + k21       + ktpeScale * vey[2] + ktppeScale * Bm1 * veVex2 + B21 * epeScale;
            const double steady22 = cpe22 + k22 + kte + ktpeScale * vez[2] + ktppeScale * Bm2 * veVex2 + B22 * epeScale;

            if (unsteady)
            {
                a00 += dt * (steady00 - B00 * epeScale) + dt * B00 * epeScale;
                a01 += dt * (steady01 - B01 * epeScale) + dt * B01 * epeScale;
                a02 += dt * (steady02 - B02 * epeScale) + dt * B02 * epeScale;
                a10 += dt * (steady10 - B10 * epeScale) + dt * B10 * epeScale;
                a11 += dt * (steady11 - B11 * epeScale) + dt * B11 * epeScale;
                a12 += dt * (steady12 - B12 * epeScale) + dt * B12 * epeScale;
                a20 += dt * (steady20 - B20 * epeScale) + dt * B20 * epeScale;
                a21 += dt * (steady21 - B21 * epeScale) + dt * B21 * epeScale;
                a22 += dt * (steady22 - B22 * epeScale) + dt * B22 * epeScale;
            }
            else
            {
                a00 += steady00;
                a01 += steady01;
                a02 += steady02;
                a10 += steady10;
                a11 += steady11;
                a12 += steady12;
                a20 += steady20;
                a21 += steady21;
                a22 += steady22;
            }

            Ae[m4+0][n4+0] += a00;
            Ae[m4+0][n4+1] += a01;
            Ae[m4+0][n4+2] += a02;
            Ae[m4+1][n4+0] += a10;
            Ae[m4+1][n4+1] += a11;
            Ae[m4+1][n4+2] += a12;
            Ae[m4+2][n4+0] += a20;
            Ae[m4+2][n4+1] += a21;
            Ae[m4+2][n4+2] += a22;

            const double ge0 = Bm0 * iNn;
            const double ge1 = Bm1 * iNn;
            const double ge2 = Bm2 * iNn;
            const double yteScale = Tsupg * vdivm * wt;
            const double ae12Scale = unsteady ? -dt : -1.0;
            Ae[m4+0][n4+3] += ae12Scale * (ge0 - yteScale * Bn0);
            Ae[m4+1][n4+3] += ae12Scale * (ge1 - yteScale * Bn1);
            Ae[m4+2][n4+3] += ae12Scale * (ge2 - yteScale * Bn2);

            const double bteScale = Tpspg * iNn;
            const double geTScale = iNm;
            const double yeScale = Tpspg * vdiv[n] * wt;
            const double ypeScale = Tpspg * iNn;
            const double ype0 = ypeScale * (Bm0*vex[0] + Bm1*vex[1] + Bm2*vex[2]);
            const double ype1 = ypeScale * (Bm0*vey[0] + Bm1*vey[1] + Bm2*vey[2]);
            const double ype2 = ypeScale * (Bm0*vez[0] + Bm1*vez[1] + Bm2*vez[2]);
            if (unsteady)
            {
                Ae[m4+3][n4+0] += bteScale * Bm0 + dt * (Bn0 * geTScale) + dt * (yeScale * Bm0 + ype0);
                Ae[m4+3][n4+1] += bteScale * Bm1 + dt * (Bn1 * geTScale) + dt * (yeScale * Bm1 + ype1);
                Ae[m4+3][n4+2] += bteScale * Bm2 + dt * (Bn2 * geTScale) + dt * (yeScale * Bm2 + ype2);
            }
            else
            {
                Ae[m4+3][n4+0] += Bn0 * geTScale + yeScale * Bm0 + ype0;
                Ae[m4+3][n4+1] += Bn1 * geTScale + yeScale * Bm1 + ype1;
                Ae[m4+3][n4+2] += Bn2 * geTScale + yeScale * Bm2 + ype2;
            }

            const double theta = Tpspg * (tmpValue * invro) * wt;
            Ae[m4+3][n4+3] += unsteady ? dt * theta : theta;
        }

        const double cv0 = iNm * ro * veVex0;
        const double cv1 = iNm * ro * veVex1;
        const double cv2 = iNm * ro * veVex2;
        const double kv0 = u * (Bm0*vex[0] + Bm1*vey[0] + Bm2*vez[0] + Bm0*vex[0] + Bm1*vex[1] + Bm2*vex[2]) * wt;
        const double kv1 = u * (Bm0*vex[1] + Bm1*vey[1] + Bm2*vez[1] + Bm0*vey[0] + Bm1*vey[1] + Bm2*vey[2]) * wt;
        const double kv2 = u * (Bm0*vex[2] + Bm1*vey[2] + Bm2*vez[2] + Bm0*vez[0] + Bm1*vez[1] + Bm2*vez[2]) * wt;
        const double gv0 = Bm0 * p * wt;
        const double gv1 = Bm1 * p * wt;
        const double gv2 = Bm2 * p * wt;
        const double ktvScale = Tsupg * ro * vdivm * wt;
        const double ktv0 = ktvScale * veVex0;
        const double ktv1 = ktvScale * veVex1;
        const double ktv2 = ktvScale * veVex2;
        const double ytvScale = Tsupg * vdivm * wt;
        const double ytv0 = ytvScale * px;
        const double ytv1 = ytvScale * py;
        const double ytv2 = ytvScale * pz;
        const double evScale = Tlsic * ro * divV * wt;
        const double ev0 = evScale * Bm0;
        const double ev1 = evScale * Bm1;
        const double ev2 = evScale * Bm2;
        const double fvScale = ro * iNm;
        const double ftvScale = Tsupg * ro * vdivm * wt;

        if (unsteady)
        {
            // Inertia is integrated the same way as in the matrix. A lumped one
            // would multiply waves of the length of an element by up to -4 in
            // every pass in which inertia prevails.
            RR3Vector mv(0.0,0.0,0.0);
            for (uint n=0;n<nen;n++)
            {
                const double mass = ro * iNiN[m][n];
                mv[0] += mass * ax[n];
                mv[1] += mass * ay[n];
                mv[2] += mass * az[n];
            }
            const double ctvScale = Tsupg * ro * vdivm;
            be[m4+0] += dt * (fvScale * g[0] + ftvScale * g[0] - (mv[0] + ctvScale * ae[0] + cv0 + kv0 - gv0 + ktv0 + ytv0 + ev0));
            be[m4+1] += dt * (fvScale * g[1] + ftvScale * g[1] - (mv[1] + ctvScale * ae[1] + cv1 + kv1 - gv1 + ktv1 + ytv1 + ev1));
            be[m4+2] += dt * (fvScale * g[2] + ftvScale * g[2] - (mv[2] + ctvScale * ae[2] + cv2 + kv2 - gv2 + ktv2 + ytv2 + ev2));
            be[m4+3] += dt * (Tpspg * (Bm0*g[0] + Bm1*g[1] + Bm2*g[2]) * wt
                             - (Tpspg * (Bm0*ae[0] + Bm1*ae[1] + Bm2*ae[2])
                                + iNm * divV
                                + Tpspg * (Bm0*veVex0 + Bm1*veVex1 + Bm2*veVex2) * wt
                                + Tpspg * ((Bm0*px + Bm1*py + Bm2*pz) * invro) * wt));
        }
        else
        {
            be[m4+0] += fvScale * g[0] + ftvScale * g[0] - (cv0 + kv0 - gv0 + ktv0 + ytv0 + ev0);
            be[m4+1] += fvScale * g[1] + ftvScale * g[1] - (cv1 + kv1 - gv1 + ktv1 + ytv1 + ev1);
            be[m4+2] += fvScale * g[2] + ftvScale * g[2] - (cv2 + kv2 - gv2 + ktv2 + ytv2 + ev2);
            be[m4+3] += Tpspg * (Bm0*g[0] + Bm1*g[1] + Bm2*g[2]) * wt
                       - (iNm * divV
                          + Tpspg * (Bm0*veVex0 + Bm1*veVex1 + Bm2*veVex2) * wt
                          + Tpspg * ((Bm0*px + Bm1*py + Bm2*pz) * invro) * wt);
        }
    }

    double detJ = this->shapeDerivations[elementID]->getJacobian(0);
    Ae *= detJ;
    be *= detJ;
}

void RSolverFluid::setVerifyJacobian(bool verifyJacobian)
{
    RSolverFluid::verifyJacobianRequested = verifyJacobian;
}

void RSolverFluid::updateNodeAcceleration()
{
    if (!this->pModel->getTimeSolver().getEnabled())
    {
        return;
    }

    const double invDt = 1.0 / this->pModel->getTimeSolver().getCurrentTimeStepSize();

    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        this->nodeAcceleration.x[i] = (this->nodeVelocity.x[i] - this->nodeVelocityOld.x[i]) * invDt;
        this->nodeAcceleration.y[i] = (this->nodeVelocity.y[i] - this->nodeVelocityOld.y[i]) * invDt;
        this->nodeAcceleration.z[i] = (this->nodeVelocity.z[i] - this->nodeVelocityOld.z[i]) * invDt;
    }
}

void RSolverFluid::verifyJacobian()
{
    const uint nEnabled = this->nodeBook.getNEnabled();
    const uint nNodes = this->pModel->getNNodes();
    const uint nElements = this->pModel->getNElements();

    // Every reassembly below has to see the field as this routine leaves it.
    // On the first pass of a solve, and whenever the mesh has just changed,
    // prepare() rebuilds the field from the boundary conditions and the node
    // book along with it, which would wipe out each perturbation and could even
    // change the size of the system in the middle of the sweep. Both are held
    // for the duration - neither the mesh nor the conditions move here.
    const uint taskIterationBackup = this->taskIteration;
    const bool meshChangedBackup = this->meshChanged;
    this->taskIteration = std::max(this->taskIteration,uint(1));
    this->meshChanged = false;

    RLogger::info("Verifying the Jacobian against a finite difference of the residual\n");
    RLogger::indent();
    RLogger::info("Unknowns:      %u\n",nEnabled);
    RLogger::info("Assemblies:    %u\n",2*nEnabled);
    if (nElements > 0)
    {
        RLogger::info("Density:       %g\n",this->elementDensity[0]);
        RLogger::info("Viscosity:     %g\n",this->elementViscosity[0]);
        RLogger::info("Density*visc.: %g\n",this->elementDensity[0]*this->elementViscosity[0]);
    }

    // Map every enabled row of the matrix back to the node and the component
    // it stands for - 0,1,2 are the velocity components, 3 is the pressure.
    std::vector<uint> dofNode(nEnabled,0);
    std::vector<uint> dofComponent(nEnabled,0);
    for (uint i=0;i<nNodes;i++)
    {
        for (uint c=0;c<4;c++)
        {
            uint position = 0;
            if (this->nodeBook.getValue(4*i+c,position))
            {
                dofNode[position] = i;
                dofComponent[position] = c;
            }
        }
    }

    // The system as it was assembled from the unperturbed field.
    const RSparseMatrix Aref(this->A);
    const RRVector bRef(this->b);

    // Hold the stabilisation parameters at the values they have for that same
    // field. They follow the velocity, but the matrix carries no derivative of
    // them, so letting them move would put an expected disagreement into every
    // term they touch and drown the one being looked for.
    this->frozenMvh.resize(nElements,0.0);
    this->frozenS.resize(nElements,RR3Vector(0.0,0.0,0.0));
    for (uint i=0;i<nElements;i++)
    {
        RR3Vector ve(this->elementVelocity.x[i],this->elementVelocity.y[i],this->elementVelocity.z[i]);
        this->frozenMvh[i] = ve.length();
        ve.normalize();
        this->frozenS[i] = ve;
    }
    this->freezeStabilization = true;

    // Ratios of the assembled entry to the measured one, kept per block of the
    // system so that a factor sitting on one block shows up as a factor.
    const uint nBlocks = 4;
    const QString blockName[nBlocks] = { "velocity / velocity",
                                         "velocity / pressure",
                                         "pressure / velocity",
                                         "pressure / pressure" };
    std::vector<std::vector<double>> blockRatios(nBlocks);

    double worstDifference = 0.0;
    uint worstRow = 0;
    uint worstColumn = 0;
    double worstAssembled = 0.0;
    double worstMeasured = 0.0;

    RRVector bPlus;
    RRVector bMinus;

    for (uint j=0;j<nEnabled;j++)
    {
        const uint node = dofNode[j];
        const uint component = dofComponent[j];

        double *field = nullptr;
        switch (component)
        {
            case 0:  field = &this->nodeVelocity.x[node]; break;
            case 1:  field = &this->nodeVelocity.y[node]; break;
            case 2:  field = &this->nodeVelocity.z[node]; break;
            default: field = &this->nodePressure[node];   break;
        }

        const double value = *field;
        const double step = RSolverFluid::differenceStep * std::max(std::fabs(value),1.0);

        *field = value + step;
        this->updateNodeAcceleration();
        this->prepare();
        bPlus = this->b;

        *field = value - step;
        this->updateNodeAcceleration();
        this->prepare();
        bMinus = this->b;

        *field = value;
        this->updateNodeAcceleration();

        for (uint i=0;i<nEnabled;i++)
        {
            // The iteration solves A*dx = b and applies x += dx, so it drives
            // b(x) to zero and the exact Newton matrix is -db/dx.
            const double measured = -(bPlus[i] - bMinus[i]) / (2.0 * step);
            const double assembled = Aref.findValue(i,j);

            const double scale = std::max(std::fabs(measured),std::fabs(assembled));
            if (scale < RConstants::eps)
            {
                continue;
            }

            const double difference = std::fabs(assembled - measured) / scale;
            if (difference > worstDifference)
            {
                worstDifference = difference;
                worstRow = i;
                worstColumn = j;
                worstAssembled = assembled;
                worstMeasured = measured;
            }

            if (std::fabs(measured) < RConstants::eps)
            {
                continue;
            }

            const uint block = (dofComponent[i] < 3 ? 0 : 2) + (component < 3 ? 0 : 1);
            blockRatios[block].push_back(assembled / measured);
        }
    }

    this->freezeStabilization = false;
    this->taskIteration = taskIterationBackup;
    this->meshChanged = meshChangedBackup;
    this->A = Aref;
    this->b = bRef;

    RLogger::info("Ratio of the assembled entry to the measured one, by block:\n");
    RLogger::indent();
    for (uint i=0;i<nBlocks;i++)
    {
        std::vector<double> &ratios = blockRatios[i];
        if (ratios.empty())
        {
            RLogger::info("%-20s no entries\n",blockName[i].toUtf8().constData());
            continue;
        }
        std::sort(ratios.begin(),ratios.end());
        RLogger::info("%-20s entries %6u | min % -12g | median % -12g | max % -12g\n",
                      blockName[i].toUtf8().constData(),
                      uint(ratios.size()),
                      ratios.front(),
                      ratios[ratios.size()/2],
                      ratios.back());

        // Entries which agree sit on one value, so grouping what is within the
        // noise of the difference tells the terms of the block apart: one group
        // at 1 and one at something else names a factor and says how much of
        // the block carries it.
        std::vector<double> groupValue;
        std::vector<uint> groupCount;
        for (uint j=0;j<ratios.size();j++)
        {
            if (!groupValue.empty() &&
                std::fabs(ratios[j] - groupValue.back()) <= 0.02 * std::max(std::fabs(groupValue.back()),1.0e-3))
            {
                groupCount.back()++;
                continue;
            }
            groupValue.push_back(ratios[j]);
            groupCount.push_back(1);
        }

        RLogger::indent();
        for (uint j=0;j<groupValue.size() && j<6;j++)
        {
            RLogger::info("%6u entries near % -12g\n",groupCount[j],groupValue[j]);
        }
        if (groupValue.size() > 6)
        {
            RLogger::info("%6u further groups\n",uint(groupValue.size())-6);
        }
        RLogger::unindent(false);
    }
    RLogger::unindent(false);

    RLogger::info("Largest relative disagreement: %g\n",worstDifference);
    RLogger::indent();
    RLogger::info("row    node %u component %u\n",dofNode[worstRow],dofComponent[worstRow]);
    RLogger::info("column node %u component %u\n",dofNode[worstColumn],dofComponent[worstColumn]);
    RLogger::info("assembled % -13g measured % -13g\n",worstAssembled,worstMeasured);
    RLogger::unindent(false);

    RLogger::info("A block whose ratio is 1 throughout is assembled correctly. A block\n");
    RLogger::info("whose ratio is the same number other than 1 throughout carries that\n");
    RLogger::info("factor too many. A scattered ratio means the term is wrong in form.\n");

    RLogger::unindent();
}

void RSolverFluid::updateResidualAndRelaxation()
{
    const double secondScale = this->scales.getSecond();
    const double scale = (secondScale * secondScale) / this->scales.getKilogram();

    this->previousResidual = this->residual;
    this->residual = RRVector::euclideanNorm(this->b) * scale;

    if (this->taskIteration == 0)
    {
        // Each solve - each time step of a transient run - starts its own
        // history and takes the full step until told otherwise.
        this->residualFirst = this->residual;
        this->previousResidual = this->residual;
        this->residualMax = this->residual;
        this->relaxation = 1.0;
        return;
    }

    this->residualMax = std::max(this->residualMax,this->residual);

    // The residual of this pass judges the step the previous pass took: the
    // matrix is not the exact derivative of the residual, so a full step can
    // overshoot and leave the field further from a solution than it started.
    // Retreat quickly when that happens and return to the full step slowly.
    // Only a rise worth reacting to counts. The residual of a stabilised flow
    // model wanders a little from pass to pass even while it is converging, and
    // retreating on every one of those stalls the iteration at a step too short
    // to make any progress.
    if (this->residual > this->previousResidual * (1.0 + RSolverFluid::relaxationRiseTolerance))
    {
        this->relaxation = std::max(this->relaxation * RSolverFluid::relaxationCutFactor,
                                    RSolverFluid::minRelaxation);
    }
    else
    {
        this->relaxation = std::min(this->relaxation * RSolverFluid::relaxationGrowFactor,1.0);
    }
}

double RSolverFluid::findTimeScale() const
{
    double v = RSolverFluid::computeStreamVelocity(*this->pModel,this->nodeVelocity,true);
    double l = 1.0 / this->scales.getMetre();

    return v/l;
}

double RSolverFluid::findReScale() const
{
    double v = RSolverFluid::computeStreamVelocity(*this->pModel,this->nodeVelocity,true);
    double l = 1.0 / this->scales.getMetre();

    double Re = (this->referenceViscosity == 0.0) ? 1.0 : this->referenceDensity * v * l / this->referenceViscosity;

    return (Re == 0.0) ? 1.0 : 1.0e-2 / Re;
}

double RSolverFluid::findWeightScale() const
{
    double v = RSolverFluid::computeStreamVelocity(*this->pModel,this->nodeVelocity,true);
    double l = 1.0 / this->scales.getMetre();

    double ws = (this->referenceViscosity == 0.0) ? 1.0 : 1.0 *  v / (this->referenceViscosity * l * l);
    if (this->pModel->getTimeSolver().getEnabled())
    {
        ws /= this->pModel->getTimeSolver().getCurrentTimeStepSize();
    }

    return ws;
}

void RSolverFluid::computeElementScales()
{
    this->elementScales.resize(this->pModel->getNElements());
    this->elementScales.fill(0.0);

#pragma omp parallel for default(shared)
    for (int64_t i=0;i<int64_t(this->pModel->getNElements());i++)
    {
        if (!this->computableElements[uint(i)])
        {
            continue;
        }
        const RElement &rElement = this->pModel->getElement(uint(i));
        double volume = 0.0;
        if (!rElement.findVolume(this->pModel->getNodes(),volume))
        {
            continue;
        }
        if (rElement.getType() == R_ELEMENT_TETRA1)
        {
            this->elementScales[uint(i)] = std::cbrt(6.0 * volume / RConstants::pi);
        }
        else if (rElement.getType() == R_ELEMENT_HEXA1)
        {
            this->elementScales[uint(i)] = std::cbrt(volume);
        }
        else
        {
            throw RError(RError::Type::Application,R_ERROR_REF,
                         "Failed to calculate element scales. Unsupported elemenent type \'%s\'.",
                         RElement::getName(rElement.getType()).toUtf8().constData());
        }
    }
}

void RSolverFluid::computeElementFreePressure(RRVector &values, RBVector &setValues)
{
    values.resize(this->pModel->getNElements());
    values.fill(0.0);
    setValues.resize(this->pModel->getNElements());
    setValues.fill(false);

#pragma omp parallel for default(shared)
    for (int64_t i=0;i<int64_t(this->pModel->getNSurfaces());i++)
    {
        const RSurface &rSurface = this->pModel->getSurface(uint(i));
        for (uint j=0;j<rSurface.getNBoundaryConditions();j++)
        {
            const RBoundaryCondition &bc = rSurface.getBoundaryCondition(j);
            if (bc.getType() != R_BOUNDARY_CONDITION_PRESSURE_IMPLICIT)
            {
                continue;
            }
            double p = 0.0;
            uint cpos = bc.findComponentPosition(R_VARIABLE_PRESSURE);
            if (cpos != RConstants::eod)
            {
                p = bc.getComponent(cpos).get(this->pModel->getTimeSolver().getCurrentTime());
            }

            for (uint k=0;k<rSurface.size();k++)
            {
                values[rSurface.get(k)] = p;
                setValues[rSurface.get(k)] = true;
            }
            break;
        }
    }
}

void RSolverFluid::buildSparseMatrixPattern(const RBVector &elementFreePressureSetValues)
{
    this->A.clear();
    this->A.setNRows(this->nodeBook.getNEnabled());
    this->A.reserveNColumns(100);

    const uint ne = this->pModel->getNElements();
    this->elementActiveDofs.assign(ne,std::vector<uint>());
    this->elementMatrixPositions.assign(ne,std::vector<uint>());
    this->elementVectorPositions.assign(ne,std::vector<uint>());

    for (uint elementID=0;elementID<ne;elementID++)
    {
        const RElement &rElement = this->pModel->getElement(elementID);

        if (R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
        {
            if (!this->computableElements[elementID])
            {
                continue;
            }
        }
        else if (R_ELEMENT_TYPE_IS_SURFACE(rElement.getType()))
        {
            if (!elementFreePressureSetValues[elementID])
            {
                continue;
            }
        }
        else
        {
            continue;
        }

        const uint dims = 4;
        const uint ndofs = rElement.size() * dims;
        std::vector<uint> &activeDofs = this->elementActiveDofs[elementID];
        std::vector<uint> &vectorPositions = this->elementVectorPositions[elementID];
        std::vector<uint> &matrixPositions = this->elementMatrixPositions[elementID];
        activeDofs.reserve(ndofs);
        vectorPositions.assign(ndofs,RConstants::eod);
        matrixPositions.assign(ndofs*ndofs,RConstants::eod);

        for (uint m=0;m<rElement.size();m++)
        {
            uint mDims = dims*m;
            uint mIdDims = dims*rElement.getNodeId(m);
            for (uint i=0;i<dims;i++)
            {
                uint mp = 0;
                uint row = mDims+i;
                if (this->nodeBook.getValue(mIdDims+i,mp))
                {
                    vectorPositions[row] = mp;
                    activeDofs.push_back(row);
                }
            }
        }

        for (uint row : activeDofs)
        {
            uint mp = vectorPositions[row];
            for (uint column : activeDofs)
            {
                this->A.addValue(mp,vectorPositions[column],0.0);
            }
        }
    }

    for (uint elementID=0;elementID<ne;elementID++)
    {
        const std::vector<uint> &activeDofs = this->elementActiveDofs[elementID];
        std::vector<uint> &vectorPositions = this->elementVectorPositions[elementID];
        std::vector<uint> &matrixPositions = this->elementMatrixPositions[elementID];
        if (activeDofs.empty())
        {
            continue;
        }

        const uint ndofs = vectorPositions.size();
        for (uint row : activeDofs)
        {
            uint mp = vectorPositions[row];
            for (uint column : activeDofs)
            {
                uint np = vectorPositions[column];
                uint columnPosition = 0;
                R_ERROR_ASSERT(this->A.findColumnPosition(mp,np,columnPosition));
                matrixPositions[row*ndofs + column] = columnPosition;
            }
        }
    }
}

void RSolverFluid::assemblyMatrix(unsigned int elementID, const RRMatrix &Ae, const RRVector &fe, RSparseMatrix &Ap, RRVector &bp)
{
    const RElement &rElement = this->pModel->getElement(elementID);
    const std::vector<uint> &activeDofs = this->elementActiveDofs[elementID];
    const std::vector<uint> &vectorPositions = this->elementVectorPositions[elementID];
    const std::vector<uint> &matrixPositions = this->elementMatrixPositions[elementID];

    // Assembly final matrix system
    uint dims = 4;
    uint ndofs = rElement.size() * dims;
    for (uint row : activeDofs)
    {
        uint mp = vectorPositions[row];
        bp[mp] += fe[row];
        for (uint column : activeDofs)
        {
            uint columnPosition = matrixPositions[row*ndofs + column];
            Ap.addValueAtPosition(mp,columnPosition,Ae[row][column]);
        }
    }
}

void RSolverFluid::applyLocalRotations(unsigned int elementID, RRMatrix &Ae)
{
    const RElement &rElement = this->pModel->getElement(elementID);
    RRMatrix T;

    bool first = true;

    for (uint i=0;i<rElement.size();i++)
    {
        uint nodeId = rElement.getNodeId(i);
        if (this->localRotations[nodeId].isActive())
        {
            if (first)
            {
                T.setIdentity(Ae.getNRows());
                first = false;
            }
            T.setBlock(this->localRotations[nodeId].getR(),4*i,4*i);
        }
    }
    if (!first)
    {
        RRMatrix Tt(T);
        Tt.transpose();

        RRMatrix Aetmp;

        RRMatrix::mlt(Tt,Ae,Aetmp);
        RRMatrix::mlt(Aetmp,T,Ae);
    }
}

double RSolverFluid::computeStreamVelocity(const RModel &rModel, const RSolverCartesianVector<RRVector> &nodeVelocity, bool averageBased)
{
    double velocity = 0.0;

    if (averageBased)
    {
#pragma omp parallel for default(shared) reduction(+:velocity)
        for (int64_t i=0;i<int64_t(rModel.getNNodes());i++)
        {
            double vx = nodeVelocity.x[uint(i)];
            double vy = nodeVelocity.y[uint(i)];
            double vz = nodeVelocity.z[uint(i)];
            velocity += std::sqrt(vx*vx + vy*vy + vz*vz);
        }
        if (rModel.getNNodes())
        {
            velocity /= double(rModel.getNNodes());
        }
    }
    else
    {
        double totalArea = 0.0;
        double totalVolurate = 0.0;

        for (uint i=0;i<rModel.getNSurfaces();i++)
        {
            const RSurface &rSurface = rModel.getSurface(i);

            bool hasVelocity = rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_INFLOW_VELOCITY);
            bool hasVolurate = rSurface.hasBoundaryCondition(R_BOUNDARY_CONDITION_INFLOW_VOLURATE);

            double v = 0.0;
            double q = 0.0;

            if (!hasVelocity && !hasVolurate)
            {
                continue;
            }

            if (hasVelocity)
            {
                const RBoundaryCondition &rBoundaryCondition = rSurface.getBoundaryCondition(R_BOUNDARY_CONDITION_INFLOW_VELOCITY);
                uint vp = rBoundaryCondition.findComponentPosition(R_VARIABLE_VELOCITY);
                if (vp != RConstants::eod)
                {
                    v = rBoundaryCondition.getComponent(vp).get(rModel.getTimeSolver().getCurrentTime());
                }
            }

            if (hasVolurate)
            {
                const RBoundaryCondition &rBoundaryCondition = rSurface.getBoundaryCondition(R_BOUNDARY_CONDITION_INFLOW_VOLURATE);
                uint vp = rBoundaryCondition.findComponentPosition(R_VARIABLE_VOLUME_FLOW_RATE);
                if (vp != RConstants::eod)
                {
                    q = rBoundaryCondition.getComponent(vp).get(rModel.getTimeSolver().getCurrentTime());
                }
            }

            double area = rSurface.findArea(rModel.getNodes(),rModel.getElements());
            if (area < RConstants::eps)
            {
                continue;
            }
            if (hasVelocity)
            {
                q = v * area;
            }
            totalArea += area;
            totalVolurate += std::abs(q);
        }

        if (totalArea < RConstants::eps)
        {
            velocity = 1.0;
        }
        else
        {
            velocity = totalVolurate / totalArea;
        }
    }

    return (velocity < RConstants::eps) ? 1.0 : velocity;
}
