#include <cmath>

#include "rsolverradiativeheat.h"
#include "rmatrixsolver.h"
#include "rhemicube.h"

const QString RSolverRadiativeHeat::surfaceTemperatureKey("radiation-surface-temperature");

RSolverRadiativeHeat::RSolverRadiativeHeat(RModel *pModel, const QString &modelFileName, const QString &convergenceFileName, RSolverSharedData &sharedData)
    : RSolverGeneric(pModel,modelFileName,convergenceFileName,sharedData)
    , referenceEmission(0.0)
    , cvgQ(-1.0)
{
    this->problemType = R_PROBLEM_RADIATIVE_HEAT;
}

RSolverRadiativeHeat::~RSolverRadiativeHeat()
{

}

bool RSolverRadiativeHeat::hasConverged() const
{
    if (this->cvgQ < 0.0)
    {
        return false;
    }

    RLogger::info("Convergence rate = %g\n",this->cvgQ);

    return (this->cvgQ < (this->taskCvgValue > 0.0 ? this->taskCvgValue : RConstants::eps));
}

double RSolverRadiativeHeat::findTemperatureScale() const
{
    return 1.0;
}

void RSolverRadiativeHeat::initialize()
{
}

void RSolverRadiativeHeat::updateScales()
{
    this->scales.setMetre(this->findMeshScale());
    this->scales.setKelvin(this->findTemperatureScale());
}

void RSolverRadiativeHeat::recover()
{
    uint heatRadiationVariablePosition = this->pModel->findVariable(R_VARIABLE_HEAT_RADIATION);

    if (heatRadiationVariablePosition != RConstants::eod)
    {
        const RVariable &rVariable = this->pModel->getVariable(heatRadiationVariablePosition);
        if (rVariable.getApplyType() == R_VARIABLE_APPLY_ELEMENT)
        {
            this->elementRadiativeHeat = rVariable.getValues();
        }
    }
}

void RSolverRadiativeHeat::storeSharedData()
{
    this->RSolverGeneric::storeSharedData();

    this->pSharedData->addData(RSolverRadiativeHeat::surfaceTemperatureKey,this->surfaceTemperature);
}

void RSolverRadiativeHeat::findSurfaceTemperature()
{
    RBVector setValues;
    this->generateVariableVector(R_VARIABLE_TEMPERATURE,this->surfaceTemperature,setValues,true,this->firstRun,this->firstRun);

    const uint temperaturePosition = this->pModel->findVariable(R_VARIABLE_TEMPERATURE);
    if (temperaturePosition == RConstants::eod)
    {
        return;
    }
    const RVariable &rTemperature = this->pModel->getVariable(temperaturePosition);
    if (rTemperature.getApplyType() != R_VARIABLE_APPLY_NODE || rTemperature.getNValues() != this->pModel->getNNodes())
    {
        return;
    }

    // Heat solvers have stored temperature on nodes. Prescribed temperature can be different in this time step.
    RBVector prescribedValues;
    RRVector prescribedTemperature;
    this->generateVariableVector(R_VARIABLE_TEMPERATURE,prescribedTemperature,prescribedValues,true,false,false);

    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        const RElement &rElement = this->pModel->getElement(i);
        if (prescribedValues[i] || !R_ELEMENT_TYPE_IS_SURFACE(rElement.getType()))
        {
            continue;
        }
        double temperature = 0.0;
        for (uint j=0;j<rElement.size();j++)
        {
            temperature += rTemperature.getValue(0,rElement.getNodeId(j));
        }
        this->surfaceTemperature[i] = temperature / double(rElement.size());
    }
}

void RSolverRadiativeHeat::prepareViewFactors()
{
    if (this->checkViewFactorHeader(this->viewFactorMatrix.getHeader()))
    {
        return;
    }

    bool reculateViewFactors = false;

    QString viewFactorMatrixFile = this->pModel->getProblemSetup().getRadiationSetup().getViewFactorMatrixFile();
    if (viewFactorMatrixFile.isEmpty())
    {
        throw RError(RError::Type::Application,R_ERROR_REF,"Missing view-factor matrix file name.");
    }

    QString recentViewFactorMatrixFile = RRadiationSetup::findRecentViewFactorMatrixFile(viewFactorMatrixFile,
                                                                                         this->pModel->getTimeSolver().getCurrentTimeStep());

    if (recentViewFactorMatrixFile.isEmpty())
    {
        reculateViewFactors = true;
    }
    else
    {
        RViewFactorMatrixHeader viewFactorMatrixHeader;
        try
        {
            RViewFactorMatrix::readHeader(recentViewFactorMatrixFile,viewFactorMatrixHeader);
        }
        catch (const RError &error)
        {
            throw RError(RError::Type::Application,R_ERROR_REF,
                         "Failed to read view factor matrix header from file \'%s\'. %s",
                         recentViewFactorMatrixFile.toUtf8().constData(),
                         error.getMessage().toUtf8().constData());
        }

        if (!this->checkViewFactorHeader(viewFactorMatrixHeader))
        {
            RLogger::info("View-factors in the file do not belong to this model or come from an older version, they are computed again.\n");
            reculateViewFactors = true;
        }
        else
        {
            try
            {
                this->viewFactorMatrix.read(recentViewFactorMatrixFile);
                if (!this->checkViewFactorHeader(this->viewFactorMatrix.getHeader()))
                {
                    reculateViewFactors = true;
                }
            }
            catch (const RError &error)
            {
                throw RError(RError::Type::Application,R_ERROR_REF,
                             "Failed to read view factor matrix header from file \'%s\'. %s",
                             recentViewFactorMatrixFile.toUtf8().constData(),
                             error.getMessage().toUtf8().constData());
            }
        }
    }

    if (reculateViewFactors)
    {
        // Generate patch surface
        this->viewFactorMatrix.getHeader().setVersion(RViewFactorMatrix::version);
        this->pModel->generatePatchInputVector(this->viewFactorMatrix.getHeader().getPatchInput());
        this->pModel->generatePatchSurface(this->viewFactorMatrix.getHeader().getPatchInput(),
                                           this->viewFactorMatrix.getPatchBook());

        // Calculate view-factors
        RHemiCube::calculateViewFactors(*this->pModel,this->viewFactorMatrix);

        // Write view-factor matrix to file
        viewFactorMatrixFile = this->pModel->writeViewFactorMatrix(this->viewFactorMatrix,viewFactorMatrixFile);

        this->pModel->getProblemSetup().getRadiationSetup().setViewFactorMatrixFile(viewFactorMatrixFile);
    }
}

void RSolverRadiativeHeat::prepare()
{
    RBVector ambientSetValues;
    RRVector elementAmbientTemperature;
    RRVector elementEmissivity;

    this->generateNodeBook(R_PROBLEM_HEAT);
    this->findSurfaceTemperature();
    this->generateVariableVector(R_VARIABLE_TEMPERATURE,elementAmbientTemperature,ambientSetValues,false,false,true);

    // Initialize view-factor matrix.
    this->prepareViewFactors();

    // Emissivity can depend on temperature. Temperature shared with other solvers is not changed.
    const RRVector sharedTemperature(this->elementTemperature);
    this->elementTemperature = this->surfaceTemperature;
    this->generateMaterialVecor(RMaterialProperty::Emissivity,elementEmissivity);
    this->elementTemperature = sharedTemperature;

    const RPatchBook &rPatchBook = this->viewFactorMatrix.getPatchBook();
    const uint nPatches = rPatchBook.getNPatches();

    // Initialize radiation heat.
    this->elementRadiativeHeat.resize(this->pModel->getNElements(),0.0);
    this->elementRadiativeHeat.fill(0.0);

    this->patchEmissivity.resize(nPatches);
    this->patchEmission.resize(nPatches);
    this->patchAmbientEmission.resize(nPatches);

    // Patch values are means over its area. Radiation depends on the fourth power of temperature, so it is
    // the emission what is averaged.
    double totalArea = 0.0;
    this->referenceEmission = 0.0;
    for (uint i=0;i<nPatches;i++)
    {
        const RUVector &rElementIDs = rPatchBook.getPatch(i).getElementIDs();
        double area = 0.0;
        double emissivity = 0.0;
        double emission = 0.0;
        double ambientEmission = 0.0;
        for (uint j=0;j<rElementIDs.size();j++)
        {
            const uint elementID = rElementIDs[j];
            double elementArea = 0.0;
            if (!this->pModel->getElement(elementID).findArea(this->pModel->getNodes(),elementArea))
            {
                continue;
            }
            area += elementArea;
            emissivity += elementArea * elementEmissivity[elementID];
            emission += elementArea * RSolverGeneric::sigma * std::pow(this->surfaceTemperature[elementID],4);
            ambientEmission += elementArea * RSolverGeneric::sigma * std::pow(elementAmbientTemperature[elementID],4);
        }
        totalArea += area;
        this->referenceEmission += emission;
        this->patchEmissivity[i] = (area > 0.0) ? emissivity / area : 0.0;
        this->patchEmission[i] = (area > 0.0) ? emission / area : 0.0;
        this->patchAmbientEmission[i] = (area > 0.0) ? ambientEmission / area : 0.0;
    }
    this->referenceEmission = (totalArea > 0.0) ? this->referenceEmission / totalArea : 0.0;

    // The system is solved for radiosity J, which is radiation leaving the patch:
    //
    //   J_i - (1 - e_i) * sum_j(F_ij * J_j) = e_i * s * T_i^4 + (1 - e_i) * (1 - sum_j(F_ij)) * s * Ta_i^4
    //
    // where part of the view which is not taken by patches belongs to the surroundings with temperature Ta.
    // Unlike the system for heat it can be solved for any emissivity. Mean emission is subtracted from all
    // values, so that small heat is not a difference of large numbers.
    this->A.clear();
    this->A.setNRows(nPatches);
    this->b.resize(nPatches);
    this->x.resize(nPatches);
    this->b.fill(0.0);
    this->x.fill(0.0);

    // Rows are pre-allocated so each outer iteration only touches its own
    // row i - no synchronization is needed inside the loop.
    #pragma omp parallel for default(shared)
    for (int64_t i=0;i<int64_t(nPatches);i++)
    {
        const double reflectivity = 1.0 - this->patchEmissivity[i];
        const RSparseVector<double> &rViewFactors = this->viewFactorMatrix.getRow(i).getViewFactors();

        double viewFactorSum = 0.0;
        this->A.addValue(i,i,1.0);
        for (uint j=0;j<uint(rViewFactors.size());j++)
        {
            viewFactorSum += rViewFactors.getValue(j);
            this->A.addValue(i,rViewFactors.getIndex(j),-reflectivity * rViewFactors.getValue(j));
        }

        this->b[i] = this->patchEmissivity[i] * (this->patchEmission[i] - this->referenceEmission)
                   + reflectivity * (1.0 - viewFactorSum) * (this->patchAmbientEmission[i] - this->referenceEmission);
    }
}

void RSolverRadiativeHeat::solve()
{
    try
    {
        RLogger::indent();
        // Matrix is not symmetric - view factors of two patches differ by the ratio of their areas.
        RMatrixSolver matrixSolver(this->pModel->getMatrixSolverConf(RMatrixSolverConf::GMRES));
        matrixSolver.solve(this->A,this->b,this->x,R_MATRIX_PRECONDITIONER_JACOBI,1);
        RLogger::unindent();
    }
    catch (const RError &)
    {
        RLogger::unindent();
        throw;
    }

    const uint nPatches = this->viewFactorMatrix.getPatchBook().getNPatches();
    const RRVector oldPatchHeat(this->patchHeat);

    // Absorbed part of the incident radiation without the emitted radiation.
    this->patchHeat.resize(nPatches);
    for (uint i=0;i<nPatches;i++)
    {
        const RSparseVector<double> &rViewFactors = this->viewFactorMatrix.getRow(i).getViewFactors();

        double viewFactorSum = 0.0;
        double incident = 0.0;
        for (uint j=0;j<uint(rViewFactors.size());j++)
        {
            viewFactorSum += rViewFactors.getValue(j);
            incident += rViewFactors.getValue(j) * this->x[rViewFactors.getIndex(j)];
        }
        incident += (1.0 - viewFactorSum) * (this->patchAmbientEmission[i] - this->referenceEmission);

        this->patchHeat[i] = this->patchEmissivity[i] * (incident - (this->patchEmission[i] - this->referenceEmission));
    }

    this->cvgQ = -1.0;
    if (this->taskIteration > 0 && oldPatchHeat.size() == nPatches)
    {
        double change = 0.0;
        for (uint i=0;i<nPatches;i++)
        {
            change += std::pow(this->patchHeat[i] - oldPatchHeat[i],2);
        }
        // Heat between surfaces with the same temperature consists only of rounding errors.
        const double heatNorm = std::max(RRVector::euclideanNorm(this->patchHeat),
                                         RConstants::eps * RRVector::euclideanNorm(this->patchEmission));
        this->cvgQ = (heatNorm > 0.0) ? std::sqrt(change) / heatNorm : 0.0;
    }
}

void RSolverRadiativeHeat::process()
{
    const RPatchBook &rPatchBook = this->viewFactorMatrix.getPatchBook();

    // Heat is given per area, so it is the same on all elements of the patch.
    for (uint i=0;i<rPatchBook.getNPatches();i++)
    {
        const RUVector &rElementIDs = rPatchBook.getPatch(i).getElementIDs();
        for (uint j=0;j<rElementIDs.size();j++)
        {
            this->elementRadiativeHeat[rElementIDs[j]] = this->patchHeat[i];
        }
    }
}

void RSolverRadiativeHeat::store()
{
    RLogger::info("Storing results\n");
    RLogger::indent();

    // Heat flux
    uint heatPos = this->pModel->findVariable(R_VARIABLE_HEAT_RADIATION);
    if (heatPos == RConstants::eod)
    {
        heatPos = this->pModel->addVariable(R_VARIABLE_HEAT_RADIATION);
        this->pModel->getVariable(heatPos).getVariableData().setMinMaxDisplayValue(
                    RStatistics::findMinimumValue(this->elementRadiativeHeat),
                    RStatistics::findMaximumValue(this->elementRadiativeHeat));
    }
    RVariable &heat =  this->pModel->getVariable(heatPos);

    heat.setApplyType(R_VARIABLE_APPLY_ELEMENT);
    heat.resize(1,this->pModel->getNElements());
    for (uint i=0;i<this->pModel->getNElements();i++)
    {
        heat.setValue(0,i,this->elementRadiativeHeat[i]);
    }

    RLogger::unindent();
}

void RSolverRadiativeHeat::statistics()
{
    this->printStats(R_VARIABLE_HEAT_RADIATION);
    this->processMonitoringPoints();
}

bool RSolverRadiativeHeat::checkViewFactorHeader(const RViewFactorMatrixHeader &viewFactorMatrixHeader) const
{
    // View factors of older versions are not correct.
    if (viewFactorMatrixHeader.getVersion() < RViewFactorMatrix::version)
    {
        return false;
    }
    if (viewFactorMatrixHeader.getPatchInput().size() != this->pModel->getNSurfaces())
    {
        return false;
    }
    if (viewFactorMatrixHeader.getNElements() != this->pModel->getNElements())
    {
        return false;
    }
    if (viewFactorMatrixHeader.getHemicubeResolution() != this->pModel->getProblemSetup().getRadiationSetup().getResolution())
    {
        return false;
    }
    std::vector<RPatchInput> patchInput;
    this->pModel->generatePatchInputVector(patchInput);
    if (viewFactorMatrixHeader.getPatchInput() != patchInput)
    {
        return false;
    }
    return true;
}
