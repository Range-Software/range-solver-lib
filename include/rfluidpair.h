#ifndef RFLUIDPAIR_H
#define RFLUIDPAIR_H

#include <rbl_bvector.h>
#include <rbl_rvector.h>
#include <rml_element_shape_derivation.h>
#include <rml_model.h>

//! Two fluids of a model in which their interface is tracked, and how elements are
//! divided between them. It is shared by solvers which need properties of both fluids.
class RFluidPair
{

    public:

        //! Part of an element which the denser fluid has.
        typedef struct _Share
        {
            //! The interface passes through the element.
            bool divided;
            //! Share of volume.
            double volume;
            //! Share of the size across the interface.
            double height;
            //! Direction across the interface.
            RR3Vector normal;
        } Share;

    protected:

        //! Volumes which materials of the denser and of the lighter fluid are taken from.
        uint volumes[2];
        //! Volume fraction of the denser fluid on elements at the beginning of the analysis.
        RRVector elementFraction;

    public:

        //! Constructor.
        RFluidPair();

        //! Find both fluids in computable volumes. Volumes whose materials have the same
        //! properties have the same fluid. An error is thrown if there are not two of them.
        void find(const RModel &rModel, const RBVector &computableElements);

        //! Material of the denser fluid.
        const RMaterial &getDenser(const RModel &rModel) const;

        //! Material of the lighter fluid.
        const RMaterial &getLighter(const RModel &rModel) const;

        //! Volume fraction of the denser fluid on elements at the beginning of the analysis.
        const RRVector &getElementFraction() const { return this->elementFraction; }

        //! Return property of a material, zero if it has none.
        static double findMaterialValue(const RMaterial &material, RMaterialProperty::Type propertyType, double temperature);

        //! Distance from the interface in multiples of its thickness, positive in the denser fluid.
        //! The profile of the interface makes it linear, what volume fraction is not.
        static double findInterfaceDistance(double fraction);

        //! Find volume fraction on nodes without the thickness of the interface. It is 1 or 0
        //! around the interface.
        static void findSharpFraction(const RModel &rModel, const RBVector &computableElements, const RRVector &nodeFraction, RRVector &sharpFraction);

        //! Find how a linear tetrahedron is divided by the interface.
        static Share findShare(const RElement &rElement, const RElementShapeDerivation &shapeDerivation, const RRVector &nodeFraction, const RRVector &sharpFraction);

};

#endif // RFLUIDPAIR_H
