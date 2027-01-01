#ifndef RMATRIXSOLVER_H
#define RMATRIXSOLVER_H

#include <rml_matrix_solver_conf.h>

#include "riterationinfo.h"
#include "rmatrixpreconditioner.h"

class RMatrixSolver
{

    protected:

        //! Matrix solver input.
        RMatrixSolverConf matrixSolverConf;
        //! Iteration ionformation.
        RIterationInfo iterationInfo;

    private:

        //! Internal initialization function.
        void _init(const RMatrixSolver *pMatrixSolver = nullptr);

    public:

        //! Constructor.
        RMatrixSolver(const RMatrixSolverConf &matrixSolverConf);

        //! Copy constructor.
        RMatrixSolver(const RMatrixSolver &matrixSolver);

        //! Destructor.
        ~RMatrixSolver();

        //! Assignment operator.
        RMatrixSolver & operator =(const RMatrixSolver &matrixSolver);

        //! Solve matrix system.
        void solve(const RSparseMatrix &A, const RRVector &b, RRVector &x, RMatrixPreconditionerType matrixPreconditionerType = R_MATRIX_PRECONDITIONER_NONE, unsigned int blockSize = 1);

        //! Disable convergence log file.
        void disableConvergenceLogFile();

        //! Return number of GMRES inner iterations which fit into the memory limit in bytes.
        //! Each needs two vectors with the size of the system. The number is never reduced
        //! below 10. There is no limit if memoryLimit is zero.
        static uint findNInnerIterations(uint nInnerIterations, uint nUnknowns, double memoryLimit);

    protected:

        //! ConjugateGradient solver.
        void solveCG(const RSparseMatrix &A, const RRVector &b, RRVector &x, RMatrixPreconditioner &P);

        //! Generalize minimal residual solver.
        void solveGMRES(const RSparseMatrix &A, const RRVector &b, RRVector &x, RMatrixPreconditioner &P);

};

#endif // RMATRIXSOLVER_H
