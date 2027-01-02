#ifndef RINTERFACEMODEL_H
#define RINTERFACEMODEL_H

#include <vector>

#include <rbl_bvector.h>
#include <rbl_rvector.h>
#include <rml_element_shape_derivation.h>
#include <rml_model.h>

#include "rsolvergeneric.h"

//! Interface between two immiscible fluids, tracked by a conservative level set.
//! Volume fraction of the first fluid is stored on nodes. It is carried by a given
//! flow field, kept sharp by compression along the interface normal, and its total
//! volume follows the flow through boundaries. It always stays between 0 and 1.
//! Only linear tetrahedra are supported.
class RInterfaceModel
{

    public:

        //! Flow field and mesh, all in the units of the solver.
        typedef struct _Flow
        {
            const RModel &rModel;
            const RBVector &computableElements;
            const std::vector<RElementShapeDerivation *> &shapeDerivations;
            const RSolverCartesianVector<RRVector> &nodeVelocity;
            //! Velocity which carries the interface where it differs from velocity of the flow,
            //! as on walls along which the interface slides. It must not cross the walls.
            const RSolverCartesianVector<RRVector> *pNodeInterfaceVelocity = nullptr;

            const RSolverCartesianVector<RRVector> &getNodeInterfaceVelocity() const
            {
                return this->pNodeInterfaceVelocity ? *this->pNodeInterfaceVelocity : this->nodeVelocity;
            }
        } Flow;

        //! Default half thickness of the interface relative to the element size.
        static const double defaultThickness;

    protected:

        //! Two nodes connected by an element, with integrals over their elements.
        typedef struct _Edge
        {
            uint n1;
            uint n2;
            //! Consistent mass.
            double mass;
            //! Advection of the second node into the first one and the other way round.
            double k12;
            double k21;
            //! Artificial diffusion which makes both of them positive.
            double diffusion;
        } Edge;

        typedef struct _Tetrahedron
        {
            uint nodes[4];
            uint edges[6];
            double volume;
            double size;
            //! Shape function derivatives.
            double B[4][3];
        } Tetrahedron;

        //! Half thickness of the interface relative to the element size.
        double thickness;

        std::vector<Tetrahedron> tetrahedra;
        std::vector<Edge> edges;
        //! Volume which belongs to each node.
        std::vector<double> nodeVolume;
        uint nMeshNodes;
        bool meshReady;

        //! Volume fraction of the first fluid on nodes.
        RRVector nodeFraction;
        //! Volume fraction at the beginning of the time step.
        RRVector nodeFractionOld;

        //! Change of the volume fraction in the last pass.
        double convergence;
        //! Number of steps the last time step was divided into.
        uint nSubsteps;

    public:

        //! Constructor.
        RInterfaceModel();

        //! Volume fraction of the first fluid on nodes.
        const RRVector &getNodeFraction() const { return this->nodeFraction; }

        //! Set volume fraction on nodes, limited to values from 0 to 1. They become
        //! values at the beginning of the time step as well.
        void setNodeFraction(const RRVector &nodeFraction);

        //! Set volume fraction on nodes from volume fraction on elements, which is 0 or 1.
        //! Nodes between the fluids get the same value, about a half, which keeps
        //! a flat interface flat and the volume exact.
        void initialize(const Flow &flow, const RRVector &elementFraction);

        //! Half thickness of the interface relative to the element size.
        double getThickness() const { return this->thickness; }
        void setThickness(double thickness);

        //! Mesh has changed, geometry has to be found again.
        void meshChanged();

        //! Current values become values at the beginning of the time step.
        void startTimeStep();

        //! Move the interface by one time step. Every pass starts from the values at the
        //! beginning of the time step, so it can be repeated with a better velocity.
        //! Values of fixed nodes do not change. All boundary nodes where fluid enters have to
        //! be fixed, because the flow does not tell which fluid it is. Sharpening would
        //! otherwise turn the faintest trace of a fluid there to a whole one.
        void solve(const Flow &flow, double timeStepSize, const RBVector &fixedNodes);

        //! The same, fixed nodes have values of given volume fraction.
        void solve(const Flow &flow, double timeStepSize, const RBVector &fixedNodes, const RRVector &fixedFraction);

        //! Largest change of the volume fraction between the last two passes.
        double getConvergence() const { return this->convergence; }

        //! Number of steps the last time step was divided into.
        uint getNSubsteps() const { return this->nSubsteps; }

        //! Find volume of the first fluid.
        double findVolume(const Flow &flow);

    protected:

        //! Find geometry of elements and edges.
        void buildMesh(const Flow &flow);

        //! Find advection on edges. Returns the longest time step for which
        //! upwinded advection creates no new maxima and minima.
        double buildAdvection(const Flow &flow);

        //! Explicit Euler step of flux-corrected advection.
        void advect(double dt, const RBVector &fixedNodes, std::vector<double> &fraction) const;

        //! Rate at which volume of the first fluid changes by flow through boundaries.
        double findVolumeRate(const Flow &flow, const std::vector<double> &fraction) const;

        //! Longest step for which diffusion of sharpen() is stable.
        double findMaxSharpeningStep() const;

        //! Compress the interface along its normal. Volume does not change unless there
        //! are fixed nodes.
        void sharpen(double step, const RBVector &fixedNodes, std::vector<double> &fraction) const;

        //! Move the interface so that the first fluid has given volume.
        void correctVolume(double volume, const RBVector &fixedNodes, std::vector<double> &fraction) const;

        double findVolume(const std::vector<double> &fraction) const;

};

#endif // RINTERFACEMODEL_H
