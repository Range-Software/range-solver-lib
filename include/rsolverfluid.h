#ifndef RSOLVERFLUID_H
#define RSOLVERFLUID_H


#include <rbl_stop_watch.h>

#include <rml_element_shape_derivation.h>

#include "rfluidpair.h"
#include "rinterfacemodel.h"
#include "rkepsilonmodel.h"
#include "rmatrixmanager.h"
#include "rsolvergeneric.h"

class FluidMatrixContainer;

class RSolverFluid : public RSolverGeneric
{

    protected:

        //! How far the residual has to come down within one solve before the
        //! iteration counts as converged, relative to where that solve started.
        //! Guards against a nearly singular system, whose increments are small
        //! because it can not move rather than because it has arrived.
        static const double residualDropRatio;
        //! Largest relative difference between inflow and outflow which is not
        //! reported.
        static const double maxFlowDifference;

        //! Step of the central difference used by verifyJacobian().
        static const double differenceStep;

        //! Number of elements crossed by the flow in the pseudo time step of the
        //! first pass, see findPseudoTimeDamping().
        static const double pseudoCourantNumber;

        //! Largest change of the volume fraction of a fluid in one pass of a converged
        //! solution.
        static const double maxInterfaceChange;
        //! Longest time step relative to sqrt(h/g), the time in which a wave crosses an
        //! element of size h. Flow and interface overshoot each other in longer ones.
        static const double maxInterfaceStepRatio;
        //! Largest time step relative to the one in which the shortest waves driven by
        //! surface tension cross an element (Brackbill, Kothe and Zemach, 1992).
        static const double maxCapillaryStepRatio;

        //! Smallest share of the computed increment the under-relaxation may
        //! fall back to. A step shorter than this buys nothing.
        static const double minRelaxation;
        //! Factor the relaxation is cut by after a pass which made the residual
        //! worse, and recovered by - its reciprocal is not used, recovery is
        //! deliberately slower than retreat - after a pass which improved it.
        static const double relaxationCutFactor;
        static const double relaxationGrowFactor;
        //! How much the residual may rise from one pass to the next before the
        //! rise counts as an overshoot rather than as the wander of a
        //! stabilised formulation.
        static const double relaxationRiseTolerance;

        //! Node height.
        RRVector freePressureNodeHeight;
        //! Element scales.
        RRVector elementScales;

        //! Element pressure.
        RRVector elementPressure;
        //! Element velocity.
        RSolverCartesianVector<RRVector> elementVelocity;
        //! Element acceleration.
        RSolverCartesianVector<RRVector> elementGravity;

        //! Node pressure.
        RRVector nodePressure;
        //! Node velocity.
        RSolverCartesianVector<RRVector> nodeVelocity;
        //! Node velocity.
        RSolverCartesianVector<RRVector> nodeVelocityOld;
        //! Node acceleration.
        RSolverCartesianVector<RRVector> nodeAcceleration;

        //! Stream velocity.
        double streamVelocity;

        //! Element density.
        RRVector elementDensity;
        //! Element viscosity.
        RRVector elementViscosity;
        //! Element turbulent viscosity, in elements touching a wall the part
        //! which the wall treatment adds. Zero in a laminar flow.
        RRVector elementTurbulentViscosity;
        //! Dimensionless wall distance of the first nodes off the wall, stored
        //! on wall nodes. Zero elsewhere.
        RRVector nodeYPlus;
        //! Node distance to the nearest wall.
        RRVector nodeWallDistance;
        //! Distance of element center to the nearest wall.
        RRVector elementWallDistance;
        //! Nodes held by a wall.
        RBVector wallNodes;
        //! Whether a turbulence model is used. It needs a wall to find distance to.
        bool turbulent;
        //! Turbulent kinetic energy and its dissipation rate, used by k-epsilon
        //! model only.
        RKEpsilonModel kEpsilonModel;

        //! Density and dynamic viscosity of the densest fluid, which set the units
        //! of the solver.
        double referenceDensity;
        double referenceViscosity;

        //! Velocity convergence.
        double cvgV;
        //! Pressure convergence.
        double cvgP;

        //! Vector of surface normals.
        std::vector<RR3Vector> elementNormals;
        //! Element gravity magnitude.
        RRVector elementGravityMagnitude;
        //! Vector of element level shape function derivatives.
        std::vector<RElementShapeDerivation *> shapeDerivations;
        //! Cached active local DOF indexes for each assembled element.
        std::vector<std::vector<uint>> elementActiveDofs;
        //! Cached global matrix positions for each element-local matrix entry.
        std::vector<std::vector<uint>> elementMatrixPositions;
        //! Cached global RHS positions for each element-local vector entry.
        std::vector<std::vector<uint>> elementVectorPositions;

        //! Per-thread assembly buffers.
        //! Rebuilt only when the sparse matrix pattern changes.
        std::vector<RSparseMatrix> threadAssemblyMatrices;
        std::vector<RRVector> threadAssemblyVectors;

        //! Stop-watches
        RStopWatch recoveryStopWatch;
        RStopWatch buildStopWatch;
        RStopWatch solverStopWatch;
        RStopWatch updateStopWatch;

        //! Statistics state (replaces function-local statics).
        uint statsCounter;
        double statsOldResidual;
        //! Residual of the current pass.
        double residual;
        //! Residual of the first pass of the current solve, which the residual
        //! of every following pass is measured against.
        double residualFirst;
        //! Residual of the previous pass of the current solve.
        double previousResidual;
        //! Largest residual of the current solve.
        double residualMax;
        //! Current value of findPseudoTimeDamping().
        double pseudoTimeDamping;
        //! Share of the computed increment which is actually applied. One means
        //! the full Newton step.
        double relaxation;

        //! Guards the one-time warm-start of x on a restarted run.
        bool xInitialized;

        //! Interface between two fluids. Volume fraction belongs to the denser one.
        RInterfaceModel interfaceModel;
        //! Materials of both fluids.
        RFluidPair fluidPair;
        //! Volume fraction of the denser fluid at the beginning of the analysis. Fluid
        //! which enters is the one which was there, unless a boundary condition gives another.
        RRVector nodeInitialFraction;
        //! Nodes of walls with friction.
        std::vector<uint> slidingNodes;
        //! Number of walls of different directions which meet in each of them, with friction
        //! or without, and their normals. Three leave no direction to slide in.
        std::vector<uint> slidingNodeNWalls;
        std::vector<std::array<RR3Vector,3>> slidingNodeNormals;
        //! Curvature of the interface, used by surface tension.
        RRVector nodeCurvature;
        //! Time step for which the interface was moved.
        uint interfaceTimeStep;
        //! Gravity before mixFluids() changes it in elements with both fluids.
        RSolverCartesianVector<RRVector> elementUniformGravity;
        //! Integral of density from the top of the model down to nodes of surfaces with
        //! implicit pressure.
        RRVector nodeDensityHead;
        //! Volumes of both fluids in units of the model.
        double fluidVolume[2];
        //! Too long time step has been reported.
        bool longInterfaceStepReported;

        //! Whether the finite-difference Jacobian check was asked for.
        static bool verifyJacobianRequested;
        //! Whether it has already run - it runs once.
        bool jacobianVerified;
        //! Whether the element routines take their stabilisation parameters
        //! from the vectors below instead of from the field being assembled.
        bool freezeStabilization;
        //! Lost flow has been reported and has not recovered since.
        bool lostFlowReported;
        //! Laminar flow with high Reynolds number has been reported.
        bool highReynoldsNumberReported;
        //! Element velocity magnitude and direction held fixed while the
        //! Jacobian check perturbs the field. Without them the difference would
        //! also measure the derivative of the stabilisation parameters, which
        //! the assembled matrix deliberately does not contain.
        RRVector frozenMvh;
        std::vector<RR3Vector> frozenS;

    public:

        //! Constructor.
        explicit RSolverFluid(RModel *pModel, const QString &modelFileName, const QString &convergenceFileName, RSolverSharedData &sharedData);

        //! Destructor.
        ~RSolverFluid() override;

        //! Check if solver has converged.
        bool hasConverged() const override;

        //! Warn if inflow and outflow differ and if flow computed as laminar is
        //! probably turbulent. Results are not changed.
        void finishTask() override;

        //! Ask for the assembled matrix to be compared against a finite
        //! difference of the residual, once, on the next solve.
        //! The check reassembles the whole system twice per degree of freedom,
        //! so it belongs on a mesh of a few elements and nowhere else.
        static void setVerifyJacobian(bool verifyJacobian);

    protected:

        //! Initialize solver.
        void initialize() override;

        //! Update scales.
        void updateScales() override;

        //! Recover previously computed results.
        void recover() override;

        //! Prepare solver.
        void prepare() override;

        //! Run matrix solver.
        void solve() override;

        //! Process solver results.
        void process() override;

        //! Store solver results.
        void store() override;

        //! Store variable with one value per node or element.
        void storeScalar(RVariableType variableType, RVariableApplyType applyType, const RRVector &values);

        //! Process statistics.
        void statistics() override;

        //! Find input vectors.
        void findInputVectors();

        //! Generate node book.
        void generateNodeBook();

        //! Compute free pressure node height.
        void computeFreePressureNodeHeight();

        //! Compute element shape derivatives.
        void computeShapeDerivatives();

        //! Clear element shape derivatives.
        void clearShapeDerivatives();

        //! Find distance of nodes and elements to the nearest wall.
        //! Return false if no wall touches the fluid.
        bool computeWallDistance();

        //! Return the largest Reynolds number ro*v*y/mu, where y is the distance
        //! to the nearest wall. In developed laminar flow through a pipe it is
        //! equal to the usual one, from mean velocity and diameter: velocity in
        //! the middle is twice the mean one and the wall is half of the diameter
        //! away. Return zero without walls.
        //! Velocity is taken from the model, in its units.
        double findReynoldsNumber();

        //! Warn once if flow computed as laminar is probably turbulent.
        void checkReynoldsNumber();

        //! Return true if interface between two fluids is tracked.
        bool tracksInterface() const;

        //! Find the two fluids and where each of them is at the beginning.
        void initializeInterface();

        //! Move the interface by the current velocity field.
        void moveInterface();

        //! Warn once if the time step is too long for the interface.
        void checkInterfaceTimeStep();

        //! Find slidingNodes and normals of their walls.
        void findSlidingNodes();

        //! Find walls and their contact angles for curvature of the interface.
        void findContactWalls();

        //! Return surface tension between the two fluids in units of the solver.
        double findSurfaceTension() const;

        //! Find velocity which carries the interface. It is the velocity of the flow, except on
        //! walls with friction. Fluid does not move there and the interface would never leave
        //! its place, so it slides with the velocity the fluid has one element away.
        void findInterfaceVelocity(RSolverCartesianVector<RRVector> &velocity) const;

        //! Find nodes of openings where fluid enters, and volume fraction of the denser fluid in it.
        void findInflowNodes(const RSolverCartesianVector<RRVector> &velocity, RBVector &inflowNodes, RRVector &inflowFraction) const;

        //! Mix density and viscosity of elements by volume fractions of fluids and find
        //! their weight. Force of surface tension is added to the weight.
        void mixFluids();

        //! Find nodeDensityHead.
        void computeDensityHead();

        //! Return true if flow is computed with k-epsilon model.
        bool usesKEpsilonModel() const;

        //! Compute turbulent kinetic energy and its dissipation rate from the current
        //! velocity field. Return false if there was no turbulence to start from
        //! and only initial values were set.
        bool computeKEpsilon();

        //! Compute turbulent viscosity from the current velocity field.
        void computeTurbulentViscosity();

        //! Compute element matrix.
        void computeElement(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidMatrixContainer> &matrixManager);

        //! Compute element matrix.
        void computeElementGeneral(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidMatrixContainer> &matrixManager);

        //! Compute tetrahedra element matrix.
        void computeElementConstantDerivative(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidMatrixContainer> &matrixManager);

        //! Return velocity used in the stabilization of pressure. It is not lower than
        //! the stream velocity: in nearly still fluid the stabilization would
        //! otherwise grow until it loses mass.
        double findStabilizationVelocity(double elementVelocity) const;

        //! Find inverse Courant number of the pseudo time step which damps the
        //! iteration of a steady laminar flow. The full step of a flow which is far
        //! from the solution would overshoot. The step grows as the residual
        //! falls, and since it is in the matrix only, the solution does not
        //! depend on it.
        double findPseudoTimeDamping() const;

        //! Update the residual of the current pass and, from how it compares
        //! with the previous one, the relaxation of the step about to be taken.
        void updateResidualAndRelaxation();

        //! Recompute the nodal acceleration from the current and the previous
        //! velocity field. solve() does this as part of the update; the
        //! Jacobian check has to do it itself, because the residual depends on
        //! the acceleration and the acceleration depends on the velocity being
        //! perturbed.
        void updateNodeAcceleration();

        //! Compare the assembled matrix against a finite difference of the
        //! residual and report where the two disagree.
        void verifyJacobian();

        //! Find time scale.
        double findTimeScale() const;

        //! Find Re scale.
        double findReScale() const;

        //! Find weight scale.
        double findWeightScale() const;

        //! Compute element scales.
        void computeElementScales();

        //! Find element free pressure.
        void computeElementFreePressure(RRVector &values, RBVector &setValues);

        //! Build reusable sparse matrix pattern.
        void buildSparseMatrixPattern(const RBVector &elementFreePressureSetValues);

        //! Assembly matrix.
        void assemblyMatrix(unsigned int elementID, const RRMatrix &Ae, const RRVector &fe, RSparseMatrix &Ap, RRVector &bp);

        //! Apply local rotations.
        void applyLocalRotations(unsigned int elementID, RRMatrix &Ae);

    public:

        //! Find volume flow rates in and out through the boundary of given volume
        //! elements from the velocity stored in the model.
        static void findFlowRates(const RModel &rModel, const RBVector &elements, double &inflow, double &outflow);

        //! Limit SUPG stabilization parameter in a transient analysis. On its own
        //! it is the time in which flow crosses half of the element, which in
        //! nearly still fluid is many time steps. Weighting of the acceleration
        //! would then outgrow the inertia and the solution would grow without
        //! limits. The limited value stays below half of the time step.
        static double limitByTimeStep(double tau, double dt);

        //! Find PSPG stabilization parameter from density, effective viscosity,
        //! velocity and size of an element. It is limited by the time step if that
        //! is not zero, see limitByTimeStep().
        static double findPressureStabilization(double ro, double u, double velocity, double h, double dt);

        //! Find stream velocity.
        static double computeStreamVelocity(const RModel &rModel,
                                            const RSolverCartesianVector<RRVector> &nodeVelocity,
                                            bool averageBased);

        //! Find dimensionless velocity u+ and wall distance y+ from the Reynolds
        //! number u*y/nu of a point near a wall, using the law of the wall of
        //! Spalding, which holds from the wall up to the logarithmic layer.
        static void findWallLaw(double wallReynolds, double &uPlus, double &yPlus);

        //! Find dimensionless wall distance from the ratio y+/u+ of the law of the wall,
        //! which is the ratio of effective and molecular viscosity of elements at walls.
        static double findYPlus(double viscosityRatio);

};

#endif // RSOLVERFLUID_H
