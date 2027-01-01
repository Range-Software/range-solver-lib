#include <algorithm>
#include <atomic>
#include <cmath>

#include <omp.h>

#include "rsolverfluid.h"
#include "rsolverfluidparticle.h"
#include "rmatrixsolver.h"

class FluidParticleMatrixContainer
{
    public:

        bool initialized;

        // Element level matricies
        RRMatrix ce;    // c (advection)
        RRMatrix ke;    // k (diffusion)

        // Element level vectors
        RRVector mv;    // m (lumped mass)
        RRVector rv;    // r (lumped saturation limited source)
        RRVector fv;    // f

    public:

        FluidParticleMatrixContainer() : initialized(false)
        {

        }

        void resize(uint nen)
        {
            this->ce.resize(nen,nen,0.0);
            this->ke.resize(nen,nen,0.0);

            this->mv.resize(nen,0.0);
            this->rv.resize(nen,0.0);
            this->fv.resize(nen,0.0);

            this->initialized = true;
        }

        void clear()
        {
            this->ce.fill(0.0);
            this->ke.fill(0.0);

            this->mv.fill(0.0);
            this->rv.fill(0.0);
            this->fv.fill(0.0);
        }
};

RSolverFluidParticle::RSolverFluidParticle(RModel *pModel, const QString &modelFileName, const QString &convergenceFileName, RSolverSharedData &sharedData)
    : RSolverGeneric(pModel,modelFileName,convergenceFileName,sharedData)
    , streamVelocity(1.0)
    , concentrationOldTimeStep(RConstants::eod)
    , concentrationNorm(0.0)
    , maximumSaturation(0.0)
    , cvgC(0.0)
    , statsCounter(0)
    , statsOldResidual(0.0)
{
    this->problemType = R_PROBLEM_FLUID_PARTICLE;
}

RSolverFluidParticle::~RSolverFluidParticle()
{
    this->clearShapeDerivatives();
}

bool RSolverFluidParticle::hasConverged() const
{
    return true;
}

void RSolverFluidParticle::generateNodeRateVector()
{
    RBVector rateSetValues;
    this->generateVariableVector(R_VARIABLE_PARTICLE_RATE,this->elementRate,rateSetValues,true,this->firstRun,this->firstRun);

    this->nodeRate.fill(0.0); // Particle rate on node is meant as an input - needs to be cleared
    this->pModel->convertElementToNodeVector(this->elementRate,rateSetValues,this->nodeRate,true);
}

double RSolverFluidParticle::computeNodeSaturationCoefficient(uint nodeID) const
{
    // Only emission (positive rate) is limited - a sink must keep removing contaminant regardless of saturation.
    if (this->maximumSaturation <= 0.0 || this->nodeRate[nodeID] <= 0.0)
    {
        return 0.0;
    }
    return this->nodeRate[nodeID] / this->maximumSaturation;
}

void RSolverFluidParticle::checkMaximumSaturation() const
{
    if (this->maximumSaturation <= 0.0)
    {
        return;
    }

    uint nExceeded = 0;
    double cMax = 0.0;
    for (uint i=0;i<this->nodeConcentration.size();i++)
    {
        // Check only prescribed values - boundary conditions and on the first run also initial conditions.
        uint position = 0;
        if (!this->firstRun && this->nodeBook.getValue(i,position))
        {
            continue;
        }
        if (this->nodeConcentration[i] > this->maximumSaturation)
        {
            nExceeded++;
            cMax = std::max(cMax,this->nodeConcentration[i]);
        }
    }

    if (nExceeded > 0)
    {
        double scale = this->scales.findScaleFactor(R_VARIABLE_PARTICLE_CONCENTRATION);
        RLogger::warning("Prescribed particle concentration on %u nodes exceeds maximum saturation (%g > %g [kg/m^3]).\n",
                         nExceeded,
                         cMax/scale,
                         this->maximumSaturation/scale);
    }
}

void RSolverFluidParticle::initialize()
{
}

void RSolverFluidParticle::updateScales()
{

}

void RSolverFluidParticle::recover()
{
    this->recoveryStopWatch.reset();
    this->recoveryStopWatch.resume();
    this->recoverVariable(R_VARIABLE_PARTICLE_CONCENTRATION,
                          R_VARIABLE_APPLY_NODE,
                          this->pModel->getNNodes(),
                          0,
                          this->nodeConcentration,
                          0.0);
    this->recoverVariable(R_VARIABLE_PARTICLE_RATE,
                          R_VARIABLE_APPLY_ELEMENT,
                          this->pModel->getNElements(),
                          0,
                          this->elementRate,
                          0.0);
    this->recoverVariable(R_VARIABLE_VELOCITY,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),0,this->nodeVelocity.x,0.0);
    this->recoverVariable(R_VARIABLE_VELOCITY,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),1,this->nodeVelocity.y,0.0);
    this->recoverVariable(R_VARIABLE_VELOCITY,R_VARIABLE_APPLY_NODE,this->pModel->getNNodes(),2,this->nodeVelocity.z,0.0);
    this->recoveryStopWatch.pause();
}

void RSolverFluidParticle::prepare()
{
    RLogger::info("Building matrix system\n");
    RLogger::indent();

    this->buildStopWatch.reset();
    this->assemblyStopWatch.reset();

    RBVector concentrationSetValues;

    if (this->taskIteration == 0 || this->meshChanged)
    {
        this->findBoundaryFaces();
    }
    // Rebuilt on every pass, nodes of walls in a turbulent flow are released below.
    this->generateNodeBook(R_PROBLEM_FLUID_PARTICLE);

    this->generateNodeVariableVector(R_VARIABLE_PARTICLE_CONCENTRATION,this->elementConcentration,concentrationSetValues,this->nodeConcentration,this->firstRun,this->firstRun);

    // Model is downscaled at this point - saturation must be scaled same as concentration.
    this->maximumSaturation = std::max(this->pModel->getProblemSetup().getParticleSetup().getMaximumSaturation(),0.0)
                            * this->scales.findScaleFactor(R_VARIABLE_PARTICLE_CONCENTRATION);


    if (this->taskIteration == 0)
    {
        this->checkMaximumSaturation();
    }

    if (this->meshChanged)
    {
        this->clearShapeDerivatives();
        this->computeShapeDerivatives();
        this->turbulentMixing.meshChanged();
    }

    // Model is downscaled at this point - diffusion coefficient [m^2/s] must be scaled as well.
    double diffusionCoefficient = std::max(this->pModel->getProblemSetup().getParticleSetup().getDiffusionCoefficient(),0.0)
                                * std::pow(this->scales.getMetre(),2) / this->scales.getSecond();
    this->elementDiffusion.resize(this->pModel->getNElements());
    this->elementDiffusion.fill(diffusionCoefficient);
    if (RTurbulentMixing::isAvailable(*this->pModel))
    {
        RLogger::info("Contaminant is carried also by eddies, turbulent Schmidt number is %g\n",RTurbulentMixing::schmidtNumber);
    }
    RRVector elementViscosity;
    RRVector elementVolume;
    this->generateMaterialVecor(RMaterialProperty::DynamicViscosity,elementViscosity);
    this->generateMaterialVecor(RMaterialProperty::Density,elementVolume);
    for (uint i=0;i<elementVolume.size();i++)
    {
        elementVolume[i] = (elementVolume[i] > 0.0) ? 1.0 / elementVolume[i] : 0.0;
    }
    this->turbulentMixing.addToConductivity(*this->pModel,
                                            this->computableElements,
                                            elementViscosity,
                                            elementVolume,
                                            RTurbulentMixing::schmidtNumber,
                                            this->elementDiffusion);
    this->turbulentMixing.releaseWalls(*this->pModel,
                                       this->problemType,
                                       this->computableElements,
                                       this->shapeDerivations,
                                       RBVector(this->pModel->getNNodes(),false),
                                       this->nodeBook,
                                       this->nodeConcentration);

    this->concentrationNorm = RRVector::euclideanNorm(this->nodeConcentration);
    this->restorePreviousTimeStep(this->nodeConcentration,this->nodeConcentrationOld,this->concentrationOldTimeStep);

    this->generateNodeRateVector();

    RBVector surfaceSetValues;
    this->generateVariableVector(R_VARIABLE_PARTICLE_FLUX,this->elementFlux,surfaceSetValues,true,false,false);
    this->generateVariableVector(R_VARIABLE_PARTICLE_MASS_TRANSFER_COEFFICIENT,this->elementMassTransferCoefficient,surfaceSetValues,true,false,false);
    this->generateVariableVector(R_VARIABLE_PARTICLE_AMBIENT_CONCENTRATION,this->elementAmbientConcentration,surfaceSetValues,true,false,false);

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

    RMatrixManager<FluidParticleMatrixContainer> matrixManager;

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
            else if (R_ELEMENT_TYPE_IS_SURFACE(element.getType()) && this->volumeFaces[elementID])
            {
                this->computeSurfaceElement(elementID,Ae,be);

                const RTimeSolver &rTimeSolver = this->pModel->getTimeSolver();
                this->turbulentMixing.addWallTerms(*this->pModel,
                                                   elementID,
                                                   rTimeSolver.getEnabled() ? rTimeSolver.getCurrentTimeStepSize() : 1.0,
                                                   Ae,
                                                   be);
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

void RSolverFluidParticle::solve()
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

    this->nodeConcentration.resize(this->pModel->getNNodes(),0.0);

    this->updateStopWatch.reset();
    this->updateStopWatch.resume();

    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        uint position = 0;
        if (this->nodeBook.getValue(i,position))
        {
            // Not clipped to zero: clipping undershoots adds contaminant mass which accumulates over time-steps.
            this->nodeConcentration[i] = this->x[position];
        }
    }

    this->turbulentMixing.setFluidValues(this->nodeConcentration);

    double c = RRVector::euclideanNorm(this->nodeConcentration);

    this->cvgC = (c - this->concentrationNorm) / this->scales.findScaleFactor(R_VARIABLE_PARTICLE_CONCENTRATION);

    this->updateStopWatch.pause();

    RLogger::unindent();
}

void RSolverFluidParticle::process()
{

}

void RSolverFluidParticle::store()
{
    RLogger::info("Storing results\n");
    RLogger::indent();

    // Nodes of walls hold concentration of the fluid next to the wall
    RRVector concentrationValues(this->nodeConcentration);
    RRVector sinks(this->pModel->getNElements(),0.0);
    RRVector sources(this->pModel->getNElements(),0.0);
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        const double q = this->elementFlux[i];
        const double beta = std::max(this->elementMassTransferCoefficient[i],0.0);
        sinks[i] = beta + ((q > 0.0 && this->maximumSaturation > 0.0) ? q / this->maximumSaturation : 0.0);
        sources[i] = q + beta * this->elementAmbientConcentration[i];
    }
    this->turbulentMixing.applyWallValues(*this->pModel,sinks,sources,concentrationValues);

    // Concentration
    uint concentrationPos = this->pModel->findVariable(R_VARIABLE_PARTICLE_CONCENTRATION);
    if (concentrationPos == RConstants::eod)
    {
        concentrationPos = this->pModel->addVariable(R_VARIABLE_PARTICLE_CONCENTRATION);

        this->pModel->getVariable(concentrationPos).getVariableData().setMinMaxDisplayValue(
                    RStatistics::findMinimumValue(this->nodeConcentration),
                    RStatistics::findMaximumValue(this->nodeConcentration));
    }
    RVariable &concentration =  this->pModel->getVariable(concentrationPos);

    concentration.setApplyType(R_VARIABLE_APPLY_NODE);
    concentration.resize(1,this->pModel->getNNodes());
    for (uint i=0;i<this->pModel->getNNodes();i++)
    {
        concentration.setValue(0,i,concentrationValues[i]);
    }

    // Relative saturation
    uint relativeSaturationPos = this->pModel->findVariable(R_VARIABLE_RELATIVE_SATURATION);
    if (this->maximumSaturation > 0.0)
    {
        if (relativeSaturationPos == RConstants::eod)
        {
            relativeSaturationPos = this->pModel->addVariable(R_VARIABLE_RELATIVE_SATURATION);

            this->pModel->getVariable(relativeSaturationPos).getVariableData().setMinMaxDisplayValue(0.0,1.0);
        }
        RVariable &relativeSaturation = this->pModel->getVariable(relativeSaturationPos);

        relativeSaturation.setApplyType(R_VARIABLE_APPLY_NODE);
        relativeSaturation.resize(1,this->pModel->getNNodes());
        for (uint i=0;i<this->pModel->getNNodes();i++)
        {
            relativeSaturation.setValue(0,i,concentrationValues[i] / this->maximumSaturation);
        }
    }
    else if (relativeSaturationPos != RConstants::eod)
    {
        // Saturation is no longer limited - remove stale results.
        this->pModel->removeVariable(relativeSaturationPos);
    }

    RLogger::unindent();
}

void RSolverFluidParticle::statistics()
{
    double scale = std::pow(this->scales.getSecond(),2) / this->scales.getKilogram();
    double residual = RRVector::euclideanNorm(this->b)*scale;
    double convergence = residual - this->statsOldResidual;
    this->statsOldResidual = residual;

    std::vector<RIterationInfoValue> cvgValues;
    cvgValues.push_back(RIterationInfoValue("Solver residual",residual));
    cvgValues.push_back(RIterationInfoValue("Solver convergence",convergence));
    cvgValues.push_back(RIterationInfoValue("Concentration convergence",this->cvgC));

    RIterationInfo::writeToFile(this->convergenceFileName,this->statsCounter,cvgValues);

    this->printStats(R_VARIABLE_PARTICLE_CONCENTRATION);
    this->processMonitoringPoints();

    RLogger::info("Convergence:   %-13g\n",residual);

    RLogger::info("Build time:    %9u [ms]\n",this->buildStopWatch.getMiliSeconds());
    RLogger::info("Assembly time: %9u [ms]\n",this->assemblyStopWatch.getMiliSeconds());
    RLogger::info("Solver time:   %9u [ms]\n",this->solverStopWatch.getMiliSeconds());
    RLogger::info("Update time:   %9u [ms]\n",this->updateStopWatch.getMiliSeconds());

    this->statsCounter++;
}

void RSolverFluidParticle::computeShapeDerivatives()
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

void RSolverFluidParticle::clearShapeDerivatives()
{
    for (uint i=0;i<this->shapeDerivations.size();i++)
    {
        delete this->shapeDerivations[i];
    }
    this->shapeDerivations.clear();
}

void RSolverFluidParticle::computeSurfaceElement(unsigned int elementID, RRMatrix &Ae, RRVector &be)
{
    // Weak surface terms, all lumped so that they only damp:
    //
    // Particle flux q (Neumann) - diffusive flux entering the domain, k * grad(C) . n = q. Integration by
    // parts of the diffusion term leaves -int( k * grad(C) . n * w ), which moves to the right hand side
    // as int( q * w ). Positive q is emission and is limited by saturation same as the particle rate,
    // q * (1 - C / cSat).
    //
    // Mass transfer (Robin) - flux entering the domain q = beta * (cInf - C).
    //
    // Backflow - flow entering through a free boundary, typically backflow at a pressure outlet, carries
    // no prescribed concentration. Advection alone would let it carry in whatever concentration the
    // boundary nodes have. Such flow is treated as an inflow of clean fluid by the weak term
    //   int( b * C * w ),  b = sum( N_o * max(-v_o.n,0) )
    // It is lumped by rows of the consistent matrix, r_n = int( N_n * b ), so that nodes with zero
    // velocity - a no-slip edge of the outlet - are flushed by backflow at neighbouring nodes as well.
    // Being a numerical treatment it is always fully implicit, so that it can not turn concentration
    // negative. Outflow and walls (v.n >= 0) are not affected. Combined with a particle flux or mass
    // transfer, the inflow carries the prescribed flux.
    // Backflow is applied only on the boundary of the computed volume, flux and mass transfer on an
    // internal face act as a sheet source.
    //
    // Nodes with prescribed concentration are eliminated during assembly.
    const RElement &element = this->pModel->getElement(elementID);
    uint nen = element.size();

    Ae.fill(0.0);
    be.fill(0.0);

    double q = this->elementFlux[elementID];
    // Negative coefficient would feed the solution.
    double beta = std::max(this->elementMassTransferCoefficient[elementID],0.0);
    double cInf = this->elementAmbientConcentration[elementID];
    bool backflow = this->boundaryFaces[elementID];

    if (q == 0.0 && beta == 0.0 && !backflow)
    {
        return;
    }

    double area = 0.0;
    if (!element.findArea(this->pModel->getNodes(),area))
    {
        return;
    }

    RR3Vector n(0.0,0.0,0.0);
    if (backflow && !element.findNormal(this->pModel->getNodes(),n[0],n[1],n[2]))
    {
        backflow = false;
    }
    if (backflow)
    {
        // Outward unit normal.
        n.normalize();
        if (this->inwardElements[elementID])
        {
            n[0] = -n[0];
            n[1] = -n[1];
            n[2] = -n[2];
        }
    }

    // Saturation limit of emitted flux.
    double sq = (q > 0.0 && this->maximumSaturation > 0.0) ? q / this->maximumSaturation : 0.0;

    bool unsteady = (this->pModel->getTimeSolver().getEnabled());
    double alpha = this->pModel->getTimeSolver().getTimeMarchApproximationCoefficient();
    double dt = this->pModel->getTimeSolver().getCurrentTimeStepSize();

    double nodeArea = area / double(nen);

    // Backflow lumped by rows of consistent surface matrix int( N_n * N_o ) scaled to element area.
    RRVector rb(nen,0.0);
    if (backflow)
    {
        const RRMatrix &iNiN = RElement::getMassMatrix(element.getType());
        double iNiNSum = 0.0;
        for (uint m=0;m<nen;m++)
        {
            for (uint o=0;o<nen;o++)
            {
                iNiNSum += iNiN[m][o];
            }
        }
        for (uint o=0;o<nen;o++)
        {
            uint nodeID = element.getNodeId(o);
            double vn = this->nodeVelocity.x[nodeID] * n[0]
                      + this->nodeVelocity.y[nodeID] * n[1]
                      + this->nodeVelocity.z[nodeID] * n[2];
            double bo = std::max(-vn,0.0);
            for (uint m=0;m<nen;m++)
            {
                rb[m] += iNiN[m][o] * bo * area / iNiNSum;
            }
        }
    }

    // At a wall in a turbulent flow these depend on concentration of the wall, nodes hold concentration
    // of the fluid next to it.
    double sink = beta + sq;
    double source = q + beta * cInf;
    this->turbulentMixing.moveSourceToFluid(elementID,sink,source);

    for (uint m=0;m<nen;m++)
    {
        uint nodeID = element.getNodeId(m);
        double r = sink * nodeArea;
        double f = source * nodeArea;
        if (unsteady)
        {
            Ae[m][m] = dt * (alpha * r + rb[m]);
            be[m] = dt * f - (1.0 - alpha) * dt * r * this->nodeConcentration[nodeID];
        }
        else
        {
            Ae[m][m] = r + rb[m];
            be[m] = f;
        }
    }
}

void RSolverFluidParticle::computeElement(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidParticleMatrixContainer> &matrixManager)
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

void RSolverFluidParticle::computeElementGeneral(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidParticleMatrixContainer> &matrixManager)
{
    const RElement &element = this->pModel->getElement(elementID);
    uint nen = element.size();
    uint nInp = RElement::getNIntegrationPoints(element.getType());

    double k = this->elementDiffusion[elementID];

    FluidParticleMatrixContainer &matrixContainer = matrixManager.getMatricies(element.getType());
    matrixContainer.clear();

    for (uint intPoint=0;intPoint<nInp;intPoint++)
    {
        const RElementShapeFunction &shapeFunc = RElement::getShapeFunction(element.getType(),intPoint);
        const RRVector &N = shapeFunc.getN();
        const RRMatrix &B = this->shapeDerivations[elementID]->getDerivative(intPoint);
        double integValue = std::fabs(this->shapeDerivations[elementID]->getJacobian(intPoint)) * shapeFunc.getW();

        // Velocity at integration point
        RR3Vector v(0.0,0.0,0.0);
        for (uint n=0;n<nen;n++)
        {
            uint nodeID = element.getNodeId(n);
            v[0] += N[n] * this->nodeVelocity.x[nodeID];
            v[1] += N[n] * this->nodeVelocity.y[nodeID];
            v[2] += N[n] * this->nodeVelocity.z[nodeID];
        }

        for (uint m=0;m<nen;m++)
        {
            for (uint n=0;n<nen;n++)
            {
                matrixContainer.ce[m][n] += integValue * N[m] * (v[0] * B[n][0] + v[1] * B[n][1] + v[2] * B[n][2]);
                matrixContainer.ke[m][n] += integValue * k * (B[m][0] * B[n][0] + B[m][1] * B[n][1] + B[m][2] * B[n][2]);
            }
            uint nodeID = element.getNodeId(m);
            matrixContainer.mv[m] += integValue * N[m];
            matrixContainer.rv[m] += integValue * N[m] * this->computeNodeSaturationCoefficient(nodeID);
            matrixContainer.fv[m] += integValue * N[m] * this->nodeRate[nodeID];
        }
    }

    this->combineElementTerms(matrixContainer,Ae,be,element);
}

void RSolverFluidParticle::computeElementConstantDerivative(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidParticleMatrixContainer> &matrixManager)
{
    const RElement &element = this->pModel->getElement(elementID);
    uint nen = element.size();

    double k = this->elementDiffusion[elementID];

    FluidParticleMatrixContainer &matrixContainer = matrixManager.getMatricies(element.getType());
    matrixContainer.clear();

    const RRVector &iN = RElement::getMassVector(element.getType());
    const RRMatrix &iNiN = RElement::getMassMatrix(element.getType());
    double wt = RElement::getTotalWeightFactor(element.getType());
    const RRMatrix &B = this->shapeDerivations[elementID]->getDerivative(0);
    double detJ = std::fabs(this->shapeDerivations[elementID]->getJacobian(0));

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
            matrixContainer.ce[m][n] = detJ * (v[0] * B[n][0] + v[1] * B[n][1] + v[2] * B[n][2]);
            matrixContainer.ke[m][n] = detJ * k * wt * (B[m][0] * B[n][0] + B[m][1] * B[n][1] + B[m][2] * B[n][2]);
        }
        uint nodeID = element.getNodeId(m);
        matrixContainer.mv[m] = detJ * iN[m];
        matrixContainer.rv[m] = detJ * iN[m] * this->computeNodeSaturationCoefficient(nodeID);
        matrixContainer.fv[m] = detJ * iN[m] * this->nodeRate[nodeID];
    }

    this->combineElementTerms(matrixContainer,Ae,be,element);
}

void RSolverFluidParticle::combineElementTerms(FluidParticleMatrixContainer &matrixContainer, RRMatrix &Ae, RRVector &be, const RElement &element) const
{
    // Advection is in advective form, int( N_m * v . grad(C) ). Discrete velocity of the flow solution is
    // not exactly divergence free (on coarse meshes div(v) of units to tens of 1/s is common). In this form
    // a uniform concentration stays uniform for any velocity, so such flow neither creates nor removes
    // particles where the concentration does not change.
    //
    // Galerkin advection alone is not stable. Its matrix has positive off-diagonal terms, through which a
    // high concentration in one node lowers it in another one. They are removed by artificial diffusion
    // between each pair of nodes (discrete upwinding), as small as possible:
    //   d_mn = max( 0, c_mn + min(k_mn,0), c_nm + min(k_nm,0) )
    // Physical diffusion counts towards it, no diffusion is added where it is strong enough on its own.
    // Rows of the added matrix sum to zero. With lumped mass each new nodal value is a weighted average of
    // its neighbours and its previous value, plus sources, and so no new maxima or minima appear.
    uint nen = element.size();

    RRMatrix &ce = matrixContainer.ce;
    const RRMatrix &ke = matrixContainer.ke;
    const RRVector &mv = matrixContainer.mv;
    const RRVector &rv = matrixContainer.rv;
    const RRVector &fv = matrixContainer.fv;

    for (uint m=0;m<nen;m++)
    {
        for (uint n=m+1;n<nen;n++)
        {
            double d = std::max(0.0,std::max(ce[m][n] + std::min(ke[m][n],0.0),
                                             ce[n][m] + std::min(ke[n][m],0.0)));
            ce[m][n] -= d;
            ce[n][m] -= d;
            ce[m][m] += d;
            ce[n][n] += d;
        }
    }

    if (!this->pModel->getTimeSolver().getEnabled())
    {
        for (uint m=0;m<nen;m++)
        {
            for (uint n=0;n<nen;n++)
            {
                Ae[m][n] = ce[m][n] + ke[m][n];
            }
            Ae[m][m] += rv[m];
            be[m] = fv[m];
        }
        return;
    }

    double alpha = this->pModel->getTimeSolver().getTimeMarchApproximationCoefficient();
    double dt = this->pModel->getTimeSolver().getCurrentTimeStepSize();

    // Weight of the previous value, m - (1-alpha)*dt*(c+k+r), must not be negative. Where the time step is
    // too long for that (large Courant number) the element is solved more implicitly.
    for (uint m=0;m<nen;m++)
    {
        double diagonal = dt * (ce[m][m] + ke[m][m] + rv[m]);
        if (diagonal > mv[m])
        {
            alpha = std::max(alpha,1.0 - mv[m] / diagonal);
        }
    }

    for (uint m=0;m<nen;m++)
    {
        be[m] = dt * fv[m];
        for (uint n=0;n<nen;n++)
        {
            double mass = (m == n) ? mv[m] : 0.0;
            double rate = ce[m][n] + ke[m][n] + ((m == n) ? rv[m] : 0.0);

            Ae[m][n] = mass + alpha * dt * rate;
            be[m] += (mass - (1.0 - alpha) * dt * rate) * this->nodeConcentration[element.getNodeId(n)];
        }
    }
}

void RSolverFluidParticle::assemblyMatrix(unsigned int elementID, const RRMatrix &Ae, const RRVector &be)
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
                fe[n] -= Ae[n][m] * this->nodeConcentration[rElement.getNodeId(m)];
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

void RSolverFluidParticle::assemblyMatrix(unsigned int elementID, const RRMatrix &Ae, const RRVector &be, RSparseMatrix &Ap, RRVector &bp)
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
                fe[n] -= Ae[n][m] * this->nodeConcentration[nodeID];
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
