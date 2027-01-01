#ifndef RKEPSILONMODEL_H
#define RKEPSILONMODEL_H

#include <vector>

#include <rbl_bvector.h>
#include <rbl_rvector.h>
#include <rml_element_shape_derivation.h>
#include <rml_model.h>

#include "rsolvergeneric.h"

//! Standard k-epsilon turbulence model.
//! Turbulent kinetic energy and its dissipation rate are carried by a given flow
//! field. Each has one equation per node with lumped sources and with just enough
//! artificial diffusion to keep the matrix free of positive off-diagonal values,
//! so neither of them can become negative.
class RKEpsilonModel
{

    public:

        //! Flow field and mesh, all in the units of the solver.
        typedef struct _Flow
        {
            const RModel &rModel;
            const RBVector &computableElements;
            const std::vector<RElementShapeDerivation *> &shapeDerivations;
            const RBVector &wallNodes;
            const RRVector &nodeWallDistance;
            const RRVector &elementDensity;
            const RRVector &elementViscosity;
            const RRVector &elementTurbulentViscosity;
            const RSolverCartesianVector<RRVector> &nodeVelocity;
            double streamVelocity;
        } Flow;

    protected:

        //! Matrix system with one unknown per node.
        class TransportSystem
        {

            protected:

                //! Off-diagonal values by rows.
                std::vector<size_t> rowStarts;
                std::vector<uint> columns;
                std::vector<double> values;
                std::vector<double> diagonal;
                std::vector<double> rhs;

            public:

                //! Build pattern from volume elements of the flow.
                void buildPattern(const Flow &flow);

                //! Return true if pattern was built for given number of nodes.
                bool hasPattern(uint nNodes) const;

                //! Set all values to zero.
                void clear();

                //! Add element matrix and vector. Positive off-diagonal values are
                //! removed by artificial diffusion, which changes the matrix.
                void add(const RElement &rElement, std::vector<double> &Ae, const std::vector<double> &be);

                //! Solve by Gauss-Seidel iterations in both directions, which
                //! converge for this kind of matrix and keep the solution positive.
                //! Values of fixed nodes and nodes without equation do not change.
                void solve(const RBVector &fixedNodes, RRVector &x) const;

        };

        //! Turbulent kinetic energy on nodes.
        RRVector nodeEnergy;
        //! Dissipation rate on nodes.
        RRVector nodeDissipation;
        //! Values at the beginning of the time step.
        RRVector nodeEnergyOld;
        RRVector nodeDissipationOld;

        TransportSystem energySystem;
        TransportSystem dissipationSystem;

        //! Relative change in the last pass.
        double energyConvergence;
        double dissipationConvergence;

    public:

        //! Constructor.
        RKEpsilonModel();

        //! Turbulent kinetic energy on nodes.
        const RRVector &getNodeEnergy() const { return this->nodeEnergy; }
        RRVector &getNodeEnergy() { return this->nodeEnergy; }

        //! Dissipation rate on nodes.
        const RRVector &getNodeDissipation() const { return this->nodeDissipation; }
        RRVector &getNodeDissipation() { return this->nodeDissipation; }

        //! Relative change of turbulent kinetic energy in the last pass.
        double getEnergyConvergence() const { return this->energyConvergence; }

        //! Relative change of dissipation rate in the last pass.
        double getDissipationConvergence() const { return this->dissipationConvergence; }

        //! Return true if there is no turbulence to start from.
        bool isEmpty() const;

        //! Mesh has changed, matrix pattern has to be built again.
        void meshChanged();

        //! Set initial values from the stream velocity and wall distance.
        void initialize(const Flow &flow, double turbulenceIntensity);

        //! Current values become values at the beginning of the time step.
        void startTimeStep();

        //! Compute one pass of both equations.
        void solve(const Flow &flow, double turbulenceIntensity);

        //! Find turbulent viscosity of an element which does not touch a wall.
        //! Maximum wall distance limits the size of eddies.
        double findTurbulentViscosity(const RElement &rElement, double density, double maxWallDistance) const;

        //! Return the largest distance of a node to the nearest wall. It is never zero.
        static double findMaxWallDistance(const RRVector &nodeWallDistance);

    protected:

        //! Prescribe values at inflow.
        void applyInflow(const Flow &flow, double turbulenceIntensity, RBVector &inflowNodes, RRVector &energy, RRVector &dissipation) const;

        //! Move values to the solution by a relaxed step and return relative change.
        static double relax(const RRVector &solution, double minValue, RRVector &values);

};

#endif // RKEPSILONMODEL_H
