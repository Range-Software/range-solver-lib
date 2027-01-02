#ifndef RSOLVERFLUIDHEAT_H
#define RSOLVERFLUIDHEAT_H

#include <rbl_stop_watch.h>
#include <rml_element_shape_derivation.h>

#include "rfluidpair.h"
#include "rmatrixmanager.h"
#include "rsolvergeneric.h"
#include "rturbulentmixing.h"

class FluidHeatMatrixContainer;

class RSolverFluidHeat : public RSolverGeneric
{

    protected:

        //! Element heat capacity vector.
        RRVector elementCapacity;
        //! Element thermal conduction vector, including mixing by eddies.
        RRVector elementConduction;
        //! Element density vector.
        RRVector elementDensity;
        //! How much less heat is conducted across the interface of two fluids than along it,
        //! and the direction across it. It is zero where there is no interface.
        RRVector elementConductionDrop;
        std::vector<RR3Vector> elementInterfaceNormal;
        //! Materials of both fluids where their interface is tracked.
        RFluidPair fluidPair;
        //! Share of volume of elements which the denser fluid has, and the one it had at the
        //! beginning of the time step. The latter is empty if it is not known.
        RRVector elementShare;
        RRVector elementShareOld;
        //! Time step for which the previous share was stored.
        uint shareTimeStep;
        //! Nodes of elements through which the interface passes.
        RBVector interfaceNodes;
        //! Change of node temperature by balanceHeat().
        RRVector nodeTemperatureCorrection;
        //! Node temperature.
        RRVector nodeTemperature;
        //! Node temperature at the end of the previous time step.
        RRVector nodeTemperaturePrevious;
        //! Time step for which the previous temperature was stored.
        uint temperaturePreviousTimeStep;
        //! Node temperature found by the previous solve, convergence is measured against it.
        RRVector nodeTemperatureIterate;
        //! Node heat vector.
        RRVector nodeHeat;
        //! Heat flux into the fluid through surface elements, from heat condition and radiation.
        RRVector elementWallHeat;
        //! Change of the heat flux with temperature of the wall, caused by radiation.
        //! The flux is elementWallHeat - elementWallSink * Tw.
        RRVector elementWallSink;
        //! Nodes of surface elements with the heat flux.
        RBVector heatedNodes;
        //! Element heat vector.
        RRVector elementHeat;
        //! Element radiation heat vector.
        RRVector elementRadiativeHeat;
        //! Element joule heat.
        RRVector elementJouleHeat;
        //! Element heat flux vector.
        std::vector<RR3Vector> elementHeatFlux;

        //! Node velocity.
        RSolverCartesianVector<RRVector> nodeVelocity;

        //! Mixing by eddies and the treatment of walls in a turbulent flow.
        //! Nodes of such walls hold temperature of the fluid while the solver runs.
        RTurbulentMixing turbulentMixing;

        //! Nodes hotter or colder than all of their neighbours, in a transient analysis.
        RBVector extremeNodes;

        //! Stream velocity.
        double streamVelocity;

        //! Temperature convergence - relative size of the last temperature change.
        double cvgT;

        //! Fluid volume element behind every surface element carrying the Forced
        //! convection condition, or RConstants::eod where there is none.
        RUVector wallFluidElements;
        //! Nodes of the walls - surface elements with a fluid element behind them.
        RBVector wallNodes;
        //! Solid node temperature recovered from the heat solver.
        //! Empty when no heat solve has run.
        RRVector solidNodeTemperature;
        //! Whether the wall nodes are held at the solid temperature.
        bool wallCoupled;
        //! Wall nodes held at the solid temperature in the current pass.
        RBVector coupledWallNodes;
        //! Node temperature the current pass started from - the previous time
        //! level of a transient solve.
        RRVector nodeTemperatureOld;
        //! Wall node temperature the last pass held the walls at - the solid
        //! temperature relaxed. Empty until the first coupled pass.
        RRVector wallTemperature;
        //! Difference between the solid temperature and the wall temperature
        //! of the previous coupled pass. Empty until the second one.
        RRVector wallResidual;
        //! Aitken relaxation factor of the wall temperature.
        double wallRelaxation;
        //! Wall heat transfer coefficient - the conductance of the first fluid
        //! element. Negative on every element which is not a wall.
        RRVector elementWallHtc;
        //! Wall reference temperature - the fluid temperature the conductance acts
        //! across. Meaningful only where elementWallHtc is not negative.
        RRVector elementWallHtt;
        //! Heat flux from walls to the fluid as it was solved. Zero on walls which are not coupled.
        RRVector elementWallFlux;
        //! True if heat exchanged by the solid and the fluid was not the same in the last time step.
        bool wallHeatDiffers;
        //! True once it was reported that the solid and the fluid did not exchange the same heat.
        bool wallHeatReported;

        //! Vector of element level shape function derivatives.
        std::vector<RElementShapeDerivation *> shapeDerivations;

        //! Stop-watches
        RStopWatch recoveryStopWatch;
        RStopWatch buildStopWatch;
        RStopWatch assemblyStopWatch;
        RStopWatch solverStopWatch;
        RStopWatch updateStopWatch;

        //! Statistics state (replaces function-local statics).
        uint statsCounter;
        double statsOldResidual;

    public:

        //! Key the wall heat transfer coefficient is shared under, so the heat
        //! solver can drive its Forced convection walls with it. An element
        //! vector, negative on every element which is not a wall.
        static const QString wallHeatTransferCoefficientKey;

        //! Key the wall reference temperature is shared under, for the same
        //! reason. An element vector paired with the coefficient.
        static const QString wallFluidTemperatureKey;

        //! Constructor.
        explicit RSolverFluidHeat(RModel *pModel, const QString &modelFileName, const QString &convergenceFileName, RSolverSharedData &sharedData);

        //! Destructor.
        ~RSolverFluidHeat() override;

        //! Check if solver has converged.
        bool hasConverged() const override;

        //! Warn if the solid and the fluid did not exchange the same heat, because they were
        //! solved too few times.
        void finishTimeStep() override;

    protected:

        //! Heat is solved here in fluids only. A solid and entities which lie on it are left to the
        //! heat solver, also if they carry a condition which both solvers read.
        void findComputableElements(RProblemType problemType) override;

        //! Find material properties of elements. Where an interface of two fluids is tracked,
        //! they follow the fluids, not the volumes in which the fluids were at the beginning.
        void findMaterialProperties();

        //! Find temperature which nodes between two fluids have at the beginning. They belong to
        //! volumes of both, and mean temperature weighted by heat capacity keeps heat of both.
        void findInterfaceTemperature();

        //! Return heat to fluids which their motion took from them. A node which the interface
        //! passes changes the fluid, but keeps its temperature, so the fluid which comes there is
        //! heated or cooled by no reason. The error is found from heat of both fluids, and it
        //! is put back to nodes at the interface. It makes none of them hotter or colder than
        //! nodes around it.
        void balanceHeat();

        //! Return thermal conductivity of the element in the given direction.
        double findDirectionalConduction(uint elementID, const RR3Vector &direction) const;

        //! Find temperature scale.
        double findTemperatureScale() const;

        //! Generate node heat input vector.
        void generateNodeHeatVector();

        //! Find the fluid volume element behind every surface element carrying
        //! the Forced convection condition, and the nodes of such walls.
        void findWallElements();

        //! Hold the wall nodes at the temperature the heat solver computed in
        //! the solid, once it has run. Until then the walls are adiabatic.
        //! The temperature is relaxed with the Aitken factor, which takes the
        //! alternation of the two solves to the coupled solution in a few passes
        //! where plain alternation can take hundreds.
        void applyWallTemperature();

        //! Compute the wall heat transfer coefficient and reference temperature.
        //! Together they reproduce the heat flux the fluid solve takes through
        //! the wall.
        void computeWallHeatTransfer();

        //! Return the heat entering the fluid through every wall node held at
        //! the solid temperature - the residual of the fluid system at that node,
        //! which is the flux consistent with the discretisation.
        RRVector computeWallReaction();

        //! Store solver results into the shared data container.
        void storeSharedData() override;

        //! Recover previously computed results from the shared data container.
        void recoverSharedData() override;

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

        //! Process statistics.
        void statistics() override;

        //! Compute element shape derivatives.
        void computeShapeDerivatives();

        //! Clear element shape derivatives.
        void clearShapeDerivatives();

        //! Return SUPG stabilization parameter of the element.
        //! sv is the derivative of shape functions along the flow multiplied by speed.
        double findStabilization(uint elementID, const RRVector &sv, const RR3Vector &velocity) const;

        //! Find nodes which are hotter or colder than all of their neighbours.
        void findExtremeNodes();

        //! Compute terms of a boundary face with backflow.
        void computeSurfaceElement(unsigned int elementID, RRMatrix &Ae, RRVector &be);

        //! Combine integrated terms of the element to its matrix and right hand side.
        void combineElementTerms(FluidHeatMatrixContainer &matrixContainer, RRMatrix &Ae, RRVector &be, const RElement &element) const;

        //! Compute element matrix.
        void computeElement(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidHeatMatrixContainer> &matrixManager);

        //! Compute element matrix.
        void computeElementGeneral(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidHeatMatrixContainer> &matrixManager);

        //! Compute tetrahedra element matrix.
        void computeElementConstantDerivative(unsigned int elementID, RRMatrix &Ae, RRVector &be, RMatrixManager<FluidHeatMatrixContainer> &matrixManager);

        //! Assembly matrix.
        void assemblyMatrix(unsigned int elementID, const RRMatrix &Ae, const RRVector &be);

        //! Assembly matrix.
        void assemblyMatrix(unsigned int elementID, const RRMatrix &Ae, const RRVector &be, RSparseMatrix &Ap, RRVector &bp);

};

#endif // RSOLVERFLUIDHEAT_H
