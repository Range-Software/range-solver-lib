#ifndef RSOLVERGENERIC_H
#define RSOLVERGENERIC_H

#include <QString>

#include <vector>

#include <rbl_book.h>
#include <rml_sparse_matrix.h>

#include "rlocalrotation.h"
#include "rscales.h"
#include "rsolvershareddata.h"

template <typename T>
struct RSolverCartesianVector
{
    public:

        T x, y, z;

};

class RSolverGeneric
{

    protected:

        //! Vacuum permittivity.
        static const double e0;
        //! Vacuum permeability.
        static const double u0;
        //! Stefan–Boltzmann constant.
        static const double sigma;

    protected:

        //! Indicator whether the mesh has changed.
        bool meshChanged;

        //! Problem type.
        RProblemType problemType;
        //! Pointer to model object.
        RModel *pModel;
        //! Model file name.
        QString modelFileName;
        //! Convergence file.
        QString convergenceFileName;
        //! Matrix M (modal analysis).
        RSparseMatrix M;
        //! Matrix A.
        RSparseMatrix A;
        //! Vector x.
        RRVector x;
        //! Vector b.
        RRVector b;
        //! Node book.
        RBook nodeBook;
        //! Local rotations.
        std::vector<RLocalRotation> localRotations;
        //! Element temperature vector.
        RRVector elementTemperature;
        //! Scales.
        RScales scales;
        //! Pointer to shared data container.
        RSolverSharedData *pSharedData;
        //! First run indicator.
        bool firstRun;
        //! Task iteration counter.
        uint taskIteration;
        //! Convergence value of the task group driving this solver.
        //! Zero or less means the group runs all of its iterations.
        double taskCvgValue;
        //! Computable elements array.
        RBVector computableElements;
        //! Includable elements array (not included in coefficient matrix).
        RBVector includableElements;
        //! Surface element inward orientation (if normal is pointing inside computable volume element).
        RBVector inwardElements;
        //! Surface elements on the boundary of the computed volume (a face of exactly one volume element).
        //! Found by findBoundaryFaces().
        RBVector boundaryFaces;
        //! Surface elements which are a face of at least one computed volume element.
        //! Found by findBoundaryFaces().
        RBVector volumeFaces;
        //! Computed volume element behind a boundary face, RConstants::eod elsewhere.
        //! Found by findBoundaryFaces().
        RUVector boundaryFaceVolumes;
        //! Second order elements of the model while the solver works with first order ones (see supportsSecondOrder()).
        std::vector<RElement> secondOrderElements;

    public:

        //! Constructor.
        RSolverGeneric(RModel *pModel, const QString &modelFileName, const QString &convergenceFileName, RSolverSharedData &sharedData);

        //! Copy constructor (deleted - solvers should not be copied).
        RSolverGeneric(const RSolverGeneric &genericSolver) = delete;

        //! Assignment operator (deleted - solvers should not be copied).
        RSolverGeneric & operator =(const RSolverGeneric &genericSolver) = delete;

        //! Destructor.
        virtual ~RSolverGeneric();

        //! Run solver.
        void run(bool firstExecution, uint taskIteration, double taskCvgValue = 0.0);

        //! Get mesh changed.
        bool getMeshChanged() const;

        //! Set mesh changed.
        void setMeshChanged(bool meshChanged);

        //! Check if solver has converged.
        virtual bool hasConverged() const = 0;

        //! Called once all iterations of a task group are finished, in a transient
        //! analysis in every time step. Results are stored in the model.
        virtual void finishTask();

        //! Called once all tasks of a time step are finished, in a steady-state analysis
        //! once at its end. Results are stored in the model.
        virtual void finishTimeStep();

        //! Called once at the end of a steady-state analysis with the number of times the solver has run.
        virtual void finishSteadyState(uint nExecutions);

        //! Number of modes the last eigen-value solve actually produced. The
        //! eigen-value solver can return fewer than were requested, so the
        //! result loop must not assume it got all of them.
        virtual uint getNComputedModes() const;

        //! Return true if the solver computes with second order elements.
        //! Otherwise it works with first order elements made of their corner nodes, nodes
        //! in the middle of edges are not a part of the solution and get values interpolated
        //! from both ends of their edge.
        virtual bool supportsSecondOrder() const;

        //! Update old records.
        static void updateOldRecords(const RTimeSolver &rTimeSolver, const QString &modelFileName);

    protected:

        //! Find element sizes.
        RRVector findElementSizes() const;

        //! Find element scale.
        double findElementScale(bool onlyVolumes = false) const;

        //! Find mesh scale.
        double findMeshScale() const;

        //! Update local rotations.
        virtual void updateLocalRotations();

        //! Clear shared data.
        virtual void clearSharedData();

        //! Store shared data.
        virtual void storeSharedData();

        //! Recover shared data.
        virtual void recoverSharedData();

        //! Initialize.
        virtual void initialize() = 0;

        //! Update scales.
        virtual void updateScales() = 0;

        //! Recover previously computed results.
        virtual void recover() = 0;

        //! Prepare solver.
        virtual void prepare() = 0;

        //! Run matrix solver.
        virtual void solve() = 0;

        //! Process solver results.
        virtual void process() = 0;

        //! Store solver results.
        virtual void store() = 0;

        //! Process statistics.
        virtual void statistics() = 0;

        //! Write results.
        void writeResults();

        //! Replace second order elements of the model by first order ones if the solver does not support them.
        void beginFirstOrderElements();

        //! Put back second order elements replaced by beginFirstOrderElements() and interpolate
        //! values of node variables to nodes in the middle of their edges.
        void endFirstOrderElements();

        //! Apply displacement if possible.
        void applyDisplacement();

        //! Remove displacement if possible.
        void removeDisplacement();

        //! Generate node book.
        void generateNodeBook(RProblemType problemType);

        //! Rebuild node book from disabled positions.
        static void rebuildNodeBook(RBook &nodeBook, const RBVector &disabledPositions);

        //! Generate material element vector.
        void generateMaterialVecor(RMaterialProperty::Type materialPropertyType, RRVector &materialPropertyValues) const;

        //! Find how radiation of surface elements changes with their temperature T. Radiative heat solver gives
        //! heat Qr at temperature Tr, and heat at a different temperature is
        //!   Qr + coefficient * (Tr - T)
        //! Without it radiation would be a fixed heat, which can not cool a surface to a balance.
        //! Coefficient is zero where there is no radiation.
        void findRadiationCoefficient(const RRVector &nodeTemperature,
                                      RRVector &coefficient,
                                      RRVector &radiationTemperature) const;

        //! Generate variable element vector from applied environment/initial/boundary condition.
        void generateVariableVector(RVariableType variableType,
                                    RRVector &variableValues,
                                    RBVector &setValues,
                                    bool boundaryConditions,
                                    bool initialConditions,
                                    bool environmentConditions,
                                    bool onlyExplicitBcs = false) const;

        //! Generate element vector of a variable prescribed by boundary, initial and environment
        //! conditions (see generateVariableVector()) and its node vector. Node values are set
        //! only where a condition is applied, others are kept. Boundary conditions take
        //! precedence at nodes: a node shared by an element with a boundary condition and one
        //! with only an initial or environment value gets the boundary condition value.
        void generateNodeVariableVector(RVariableType variableType,
                                        RRVector &elementValues,
                                        RBVector &setValues,
                                        RRVector &nodeValues,
                                        bool initialConditions,
                                        bool environmentConditions) const;

        //! Generate element vector holding the heat source density prescribed by
        //! the Heat boundary condition.
        //! The condition prescribes the total heat input [W] for the whole entity,
        //! while the assembly integrates the element value over the element measure.
        //! The total is therefore spread over the measure of the entity it is
        //! applied to - its volume, area or length - which turns it into [W/m^3],
        //! [W/m^2] or [W/m] respectively. A point entity carries no measure, so the
        //! total is split evenly between its elements.
        void generateHeatVector(RRVector &heatValues, RBVector &setValues) const;

        //! Return summed measure - volume, area or length - of all computable
        //! elements of the group. Point groups return the number of such elements.
        double findElementGroupMeasure(const RElementGroup &rElementGroup) const;

        //! Recover variable.
        void recoverVariable(RVariableType variableType,
                             RVariableApplyType applyType,
                             uint expectedSize,
                             uint vectorPosition,
                             RRVector &variableValues,
                             double defaultValue) const;

        //! Set values of unknown nodes to the end of the previous time step.
        //! A problem can be solved many times in one time step (iterations of a task group). Every such
        //! solve has to start from the same state, otherwise each of them would advance the solution by
        //! a whole time step. The first solve of a time step stores the state, the following ones
        //! restore it. Nodes which are not solved for (see node book) are left as they are, they are
        //! prescribed or belong to another solver of the same variable.
        void restorePreviousTimeStep(RRVector &nodeValues, RRVector &nodeValuesOld, uint &oldTimeStep) const;

        //! Sunc values with shared data.
        void syncShared(const QString &keyName, RRVector &values);

        //! Find computable elements based on assigned material properties or has boundary condition assigned.
        virtual void findComputableElements(RProblemType problemType);

        //! Throw an error if there is a computable volume element without shape functions.
        //! It would add nothing to the system of equations and results would be wrong.
        void checkElementTypes() const;

        //! Find includable elements (not computed in coefficient matrix) - all points are computable.
        void findIncludableElements();

        //! Find inward surface elements (normal is pointing inside computable element).
        void findInwardElements();

        //! Process monitoring points.
        void processMonitoringPoints() const;

        //! Print results statistics.
        void printStats(RVariableType variableType) const;

        //! Find surface elements on the boundary of the computed volume.
        void findBoundaryFaces();

};

#endif // RSOLVERGENERIC_H
