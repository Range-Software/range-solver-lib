#ifndef RSOLVER_H
#define RSOLVER_H

#include "rsolvershareddata.h"
#include <rml_problem_type.h>
#include <rml_problem_task_item.h>

class RModel;
class RSolverGeneric;

class RSolver
{

    protected:

        //! Pointer to model object.
        RModel *pModel;
        //! Model file name.
        QString modelFileName;
        //! Convergence file name.
        QString convergenceFileName;
        //! Shared variables.
        RSolverSharedData sharedData;
        //! Map of solvers.
        QMap<RProblemTypeMask,RSolverGeneric*> solvers;
        //! Map of sover type and execution count.
        QMap<RProblemType,uint> solversExecutionCount;

    private:

        //! Internal initialization function.
        void _init();

    public:

        //! Constructor.
        RSolver(RModel &model, const QString &modelFileName, const QString &convergenceFileName);

        //! Copy constructor (deleted to prevent double-free of solvers).
        RSolver(const RSolver &solver) = delete;

        //! Assignment operator (deleted to prevent double-free of solvers).
        RSolver & operator =(const RSolver &solver) = delete;

        //! Destructor.
        ~RSolver();

        //! Run solver.
        void run();

    protected:

        //! Throw an error if the problem types can not be solved with the model settings.
        //! Heat and contaminants take material of a volume, which does not follow moving fluids.
        void checkProblemTypes() const;

        //! Run a steady-state analysis.
        void runSteadyState();

        //! Run single solver.
        void runSingle();

        //! Run single solver for given problem task.
        //! Return task convergence status (true = converged).
        bool runProblemTask(const RProblemTaskItem &problemTaskItem, uint taskIteration, double cvgValue);

};

#endif // RSOLVER_H
