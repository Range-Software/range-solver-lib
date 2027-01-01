#ifndef RTURBULENTMIXING_H
#define RTURBULENTMIXING_H

#include <vector>

#include <rbl_book.h>
#include <rbl_bvector.h>
#include <rbl_rvector.h>
#include <rml_element_shape_derivation.h>
#include <rml_model.h>

//! Mixing of heat and contaminants by eddies.
//! It is found from turbulent viscosity and dimensionless wall distance, which
//! were stored with the velocity by a turbulence model. Without them the flow is
//! laminar and nothing is changed.
//! Heat and contaminants differ only in the meaning of values:
//!   value        - temperature,            or concentration
//!   conductivity - thermal conductivity k, or diffusion coefficient D
//!   capacity     - heat capacity c,        or 1/ro
//! Their Prandtl (Schmidt) number is mu*capacity/conductivity.
//!
//! Walls with prescribed value need a wall treatment. The layer in which the value
//! changes is usually much thinner than the elements. If nodes of the wall were
//! held at the prescribed value, flow would carry it from them directly to the
//! stream wherever edges of elements are not parallel to the wall, and the flux
//! would be several times too high. Nodes of the wall therefore hold the value of
//! the fluid near the wall, and the flux enters them through the resistance given by
//! the law of the wall.
class RTurbulentMixing
{

    public:

        //! Ratio of turbulent viscosity to turbulent diffusivity of heat.
        static const double prandtlNumber;
        //! Ratio of turbulent viscosity to turbulent diffusivity of contaminants.
        static const double schmidtNumber;

        //! Conductivity which an element at a wall would need to have the resistance of
        //! given part of the layer between the wall and the nodes off the wall.
        typedef struct _WallConductivity
        {
            //! The whole layer.
            double total;
            //! Part between the wall and the fluid represented by nodes of the wall.
            double surface;
            //! The rest, which is inside of the element.
            double element;
        } WallConductivity;

    protected:

        //! Conductivity of the layer at a wall, by volume elements.
        RRVector totalConductivity;
        RRVector surfaceConductivity;
        //! Nodes which neighbour with a wall law, y+ > 0.
        RBVector lawNodes;

        //! Transfer coefficients of walls along which the fluid moves, by surface elements.
        //! Zero elsewhere.
        RRVector surfaceCoefficient;
        RRVector totalCoefficient;
        //! Walls with prescribed value, by surface elements.
        RBVector wallFaces;
        //! Nodes of walls with prescribed value.
        RBVector wallNodes;
        //! Nodes whose value is not held.
        RBVector solvedNodes;
        //! Values prescribed at walls.
        RRVector wallValues;
        //! Values of the fluid found by the last solution.
        RRVector fluidValues;

    public:

        //! Return true if the model contains results of a turbulence model.
        static bool isAvailable(const RModel &rModel);

        //! Return dimensionless difference between a wall and fluid in dimensionless
        //! distance yPlus (Kader, 1981), T+ = (Tw-T)*ro*c*uTau/q.
        static double findWallLaw(double yPlus, double prandtlNumber);

        //! Return conductivity of the layer at a wall. In the logarithmic layer a node of
        //! the wall represents the fluid in 1/e of the distance of the nodes off the
        //! wall, in the viscous sublayer it is at the wall.
        static WallConductivity findWallConductivity(double yPlus, double prandtlNumber, double conductivity);

        //! Add mixing by eddies to conductivity of volume elements.
        //! Model and vectors are in the same units.
        void addToConductivity(const RModel &rModel,
                               const RBVector &elements,
                               const RRVector &elementViscosity,
                               const RRVector &elementCapacity,
                               double turbulentPrandtlNumber,
                               RRVector &elementConductivity);

        //! Apply the treatment to walls whose nodes are all held, which means that they
        //! have no position in the book. They are given a position, and their values are
        //! replaced by values of the fluid.
        //! Values on nodes with a source at a wall are values of the wall until the first
        //! solution, and are replaced as well.
        void releaseWalls(const RModel &rModel,
                          RProblemType problemType,
                          const RBVector &elements,
                          const std::vector<RElementShapeDerivation *> &shapeDerivations,
                          const RBVector &sourceNodes,
                          RBook &nodeBook,
                          RRVector &nodeValues);

        //! Return true if node belongs to a wall with the treatment.
        bool isWallNode(uint nodeID) const { return (nodeID < this->wallNodes.size() && this->wallNodes[nodeID]); }

        //! Return true if surface element is a wall with the treatment.
        bool isWall(uint elementID) const { return (elementID < this->wallFaces.size() && this->wallFaces[elementID]); }

        //! Return value prescribed at a node of a wall with the treatment.
        double getWallValue(uint nodeID) const { return this->wallValues[nodeID]; }

        //! Return transfer coefficient between a wall with the treatment and the nodes off the wall.
        double getTotalCoefficient(uint elementID) const { return this->totalCoefficient[elementID]; }

        //! Return conductivity of the whole layer at a wall, or given conductivity of an
        //! element which is not at a wall.
        double findTotalConductivity(uint elementID, double conductivity) const;

        //! Add flux through a wall with the treatment to the element system, multiplied
        //! by time step. It is always implicit.
        void addWallTerms(const RModel &rModel, uint elementID, double timeStepSize, RRMatrix &Ae, RRVector &be) const;

        //! Move a source (source - sink * wall value), given per area of a wall without
        //! prescribed value, to the fluid represented by nodes of the wall.
        //! Nothing is changed elsewhere.
        void moveSourceToFluid(uint elementID, double &sink, double &source) const;

        //! Keep solution for the next one.
        void setFluidValues(const RRVector &nodeValues) { this->fluidValues = nodeValues; }

        //! Replace values of the fluid by values at walls.
        //! Sinks and sources are the same as for moveSourceToFluid(), by surface elements.
        void applyWallValues(const RModel &rModel, const RRVector &sinks, const RRVector &sources, RRVector &nodeValues) const;

        //! Values of the fluid do not belong to the mesh any more.
        void meshChanged() { this->fluidValues.clear(); }

    protected:

        //! Forget all walls.
        void clearWalls();

        //! Return sum of derivatives of shape functions along the normal of a face, over
        //! nodes of the volume element which are not on the face. It is 1/height of a
        //! tetrahedron.
        static double findWallGradient(const RModel &rModel, uint faceID, uint volumeElementID, const RElementShapeDerivation &shapeDerivation);

};

#endif // RTURBULENTMIXING_H
