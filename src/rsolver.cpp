#include <rbl_application_state.h>

#include <rml_file_utils.h>

#include "rsolver.h"
#include "rsolveracoustic.h"
#include "rsolverfluidparticle.h"
#include "rsolverelectrostatics.h"
#include "rsolvermagnetostatics.h"
#include "rsolverfluid.h"
#include "rsolverfluidheat.h"
#include "rsolverheat.h"
#include "rsolvermesh.h"
#include "rsolverpotential.h"
#include "rsolverradiativeheat.h"
#include "rsolverstress.h"
#include "rsolverwave.h"

void RSolver::_init()
{
    this->checkProblemTypes();

    RProblemTypeMask problemTypeMask = this->pModel->getProblemTaskTree().getProblemTypeMask();

    RRVector elementTemperature(this->pModel->getNElements(),RVariable::getInitValue(R_VARIABLE_TEMPERATURE));
    const uint temperaturePosition = this->pModel->findVariable(R_VARIABLE_TEMPERATURE);
    if ((problemTypeMask & R_PROBLEM_FLUID_HEAT) && this->pModel->getProblemSetup().getRestart() && temperaturePosition != RConstants::eod)
    {
        // Flow is computed before heat. Without temperature of the last results it would start
        // with density of a cold fluid.
        const RVariable &temperature = this->pModel->getVariable(temperaturePosition);
        if (temperature.getApplyType() == R_VARIABLE_APPLY_NODE && temperature.getNValues() == this->pModel->getNNodes())
        {
            this->pModel->convertNodeToElementVector(temperature.getValues(0),elementTemperature);
        }
    }
    this->sharedData.addData("element-temperature",elementTemperature);

    std::vector<RProblemType> problemTypes = RProblem::getTypes(problemTypeMask);
    for (uint i=0;i<problemTypes.size();i++)
    {
        QString problemConvergenceFileName(RFileUtils::getFileNameWithSuffix(this->convergenceFileName,RProblem::getId(problemTypes[i])));
        if (problemTypes[i] == R_PROBLEM_ACOUSTICS)
        {
            this->solvers[problemTypes[i]] = new RSolverAcoustic(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
        else if (problemTypes[i] == R_PROBLEM_FLUID_PARTICLE)
        {
            this->solvers[problemTypes[i]] = new RSolverFluidParticle(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
        else if (problemTypes[i] == R_PROBLEM_ELECTROSTATICS)
        {
            this->solvers[problemTypes[i]] = new RSolverElectrostatics(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
        else if (problemTypes[i] == R_PROBLEM_MAGNETOSTATICS)
        {
            this->solvers[problemTypes[i]] = new RSolverMagnetostatics(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
        else if (problemTypes[i] == R_PROBLEM_FLUID)
        {
            this->solvers[problemTypes[i]] = new RSolverFluid(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
        else if (problemTypes[i] == R_PROBLEM_FLUID_HEAT)
        {
            this->solvers[problemTypes[i]] = new RSolverFluidHeat(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
        else if (problemTypes[i] == R_PROBLEM_RADIATIVE_HEAT)
        {
            this->solvers[problemTypes[i]] = new RSolverRadiativeHeat(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
        else if (problemTypes[i] == R_PROBLEM_HEAT)
        {
            this->solvers[problemTypes[i]] = new RSolverHeat(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
        else if (problemTypes[i] == R_PROBLEM_STRESS)
        {
            this->solvers[problemTypes[i]] = new RSolverStress(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData,false);
        }
        else if (problemTypes[i] == R_PROBLEM_STRESS_MODAL)
        {
            this->solvers[problemTypes[i]] = new RSolverStress(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData,true);
        }
        else if (problemTypes[i] == R_PROBLEM_POTENTIAL)
        {
            this->solvers[problemTypes[i]] = new RSolverPotential(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
        else if (problemTypes[i] == R_PROBLEM_WAVE)
        {
            // NOT WORKING
            this->solvers[problemTypes[i]] = new RSolverWave(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
        else if (problemTypes[i] == R_PROBLEM_MESH)
        {
            this->solvers[problemTypes[i]] = new RSolverMesh(this->pModel,this->modelFileName,problemConvergenceFileName,this->sharedData);
        }
    }

    // if not restarting clear results data.
    if (!this->pModel->getProblemSetup().getRestart())
    {
        this->pModel->removeAllVariables();
    }
}

RSolver::RSolver(RModel &model, const QString &modelFileName, const QString &convergenceFileName)
    : pModel(&model)
    , modelFileName(modelFileName)
    , convergenceFileName(convergenceFileName)
{
    this->_init();
}

RSolver::~RSolver()
{
    foreach (RSolverGeneric *solver, this->solvers)
    {
        delete solver;
    }
}

void RSolver::run()
{
    RTimeSolver &timeSolver = this->pModel->getTimeSolver();
    timeSolver.harmonizeTimesWithInput(this->pModel->getProblemSetup().getRestart());

    // A harmonic acoustic analysis is a frequency domain analysis - the solver
    // sweeps frequencies internally and must not be driven by the time loop.
    bool harmonicAcoustics = (this->pModel->getProblemTaskTree().getProblemTypeMask() & R_PROBLEM_ACOUSTICS) &&
                             (this->pModel->getProblemSetup().getAcousticSetup().getAnalysisType() == R_ACOUSTIC_ANALYSIS_HARMONIC);

    if (harmonicAcoustics)
    {
        if (timeSolver.getEnabled())
        {
            RLogger::warning("Harmonic acoustic analysis is solved in the frequency domain - time stepping is skipped.\n");
        }
        // The time solver setup is left untouched so that switching back to a
        // transient analysis does not lose it.
        this->runSteadyState();
    }
    else if (timeSolver.getEnabled() && RProblem::getTimeSolverEnabled(this->pModel->getProblemTaskTree().getProblemTypeMask()))
    {
        if (this->pModel->getProblemSetup().getRestart())
        {
            timeSolver.setNextTimeStep();
        }
        RSolverGeneric::updateOldRecords(timeSolver,this->modelFileName);

        do {
            RLogger::info("time step: %9u of %-9u | time = % 12e [sec] | dt = % 12e [sec]\n",
                          timeSolver.getCurrentTimeStep()+1,
                          timeSolver.getNTimeSteps(),
                          timeSolver.getCurrentTime(),
                          timeSolver.getCurrentTimeStepSize());
            timeSolver.setComputedTime(timeSolver.getCurrentTime());

            RLogger::indent();
            this->runSingle();
            RLogger::unindent();

            if (RApplicationState::getInstance().getStateType() == R_APPLICATION_STATE_STOP)
            {
                break;
            }
        } while (timeSolver.setNextTimeStep() != RConstants::eod);
    }
    else
    {
        timeSolver.setCurrentTimeStep(0);
        timeSolver.setComputedTime(0.0);
        timeSolver.setTimes(RTimeSolver::findTimesVector(1, 0.0, 0.0));
        this->runSteadyState();
    }
}

void RSolver::checkProblemTypes() const
{
    if (!this->pModel->getProblemSetup().getFluidSetup().getInterfaceTracking())
    {
        return;
    }
    const RProblemTypeMask problemTypeMask = this->pModel->getProblemTaskTree().getProblemTypeMask();
    if (problemTypeMask & R_PROBLEM_FLUID_PARTICLE)
    {
        throw RError(RError::Type::Application,R_ERROR_REF,
                     "Problem type \'%s\' can not be solved when interface of two fluids is tracked.",
                     RProblem::getName(R_PROBLEM_FLUID_PARTICLE).toUtf8().constData());
    }
}

void RSolver::runSteadyState()
{
    this->runSingle();

    if (RApplicationState::getInstance().getStateType() == R_APPLICATION_STATE_STOP)
    {
        return;
    }
    for (auto iter=this->solversExecutionCount.constBegin();iter!=this->solversExecutionCount.constEnd();++iter)
    {
        this->solvers[iter.key()]->finishSteadyState(iter.value());
    }
}

void RSolver::runSingle()
{
    const RProblemTaskItem &taskTree = this->pModel->getProblemTaskTree();
    this->runProblemTask(taskTree,0,taskTree.getCvgValue());

    if (RApplicationState::getInstance().getStateType() == R_APPLICATION_STATE_STOP)
    {
        return;
    }
    for (auto iter=this->solversExecutionCount.constBegin();iter!=this->solversExecutionCount.constEnd();++iter)
    {
        this->solvers[iter.key()]->finishTimeStep();
    }
}

bool RSolver::runProblemTask(const RProblemTaskItem &problemTaskItem, uint taskIteration, double cvgValue)
{
    bool converged = false;

    if (problemTaskItem.getProblemType() == R_PROBLEM_NONE)
    {
        for (uint i=0;i<problemTaskItem.getNIterations();i++)
        {
            uint nConverged = 0;
            RLogger::info("Problem task iteration: %u of %u\n",i+1,problemTaskItem.getNIterations());
            RLogger::indent();
            for (uint j=0;j<problemTaskItem.getNChildren();j++)
            {
                if (this->runProblemTask(problemTaskItem.getChild(j),i,problemTaskItem.getCvgValue()))
                {
                    nConverged++;
                }
            }
            if (nConverged == problemTaskItem.getNChildren())
            {
                converged = true;
            }
            RLogger::unindent();
            if (converged)
            {
                RLogger::info("All sub-tasks have converged.\n");
                break;
            }

            if (RApplicationState::getInstance().getStateType() == R_APPLICATION_STATE_STOP)
            {
                break;
            }
        }
        for (uint i=0;i<problemTaskItem.getNChildren();i++)
        {
            const RProblemType problemType = problemTaskItem.getChild(i).getProblemType();
            if (problemType != R_PROBLEM_NONE && this->solversExecutionCount.contains(problemType))
            {
                this->solvers[problemType]->finishTask();
            }
        }
    }
    else
    {
        if (this->solvers.contains(problemTaskItem.getProblemType()))
        {
            RProblemType problemType = problemTaskItem.getProblemType();
            if (!this->solversExecutionCount.contains(problemType))
            {
                this->solversExecutionCount[problemType] = 0;
            }
            uint executionCount = this->solversExecutionCount[problemType];

            bool firstExecution = (executionCount == 0);

            RLogger::info("Solving problem task: %s\n",RProblem::getName(problemTaskItem.getProblemType()).toUtf8().constData());
            RLogger::indent();

            this->solvers[problemType]->run(firstExecution,taskIteration,cvgValue);
            converged = this->solvers[problemTaskItem.getProblemType()]->hasConverged();
            if (this->solvers[problemTaskItem.getProblemType()]->getMeshChanged())
            {
                RProblemTypeMask problemTypeMask = this->pModel->getProblemTaskTree().getProblemTypeMask();
                std::vector<RProblemType> problemTypes = RProblem::getTypes(problemTypeMask);
                for (uint i=0;i<problemTypes.size();i++)
                {
                    this->solvers[problemTypes[i]]->setMeshChanged(true);
                }
            }

            RLogger::unindent();

            this->solversExecutionCount[problemType]++;
        }
    }

    return converged;
}
