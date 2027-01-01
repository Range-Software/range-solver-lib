#ifndef RSOLVERRADIATIVEHEAT_H
#define RSOLVERRADIATIVEHEAT_H

#include <rbl_rvector.h>

#include "rsolvergeneric.h"


class RSolverRadiativeHeat : public RSolverGeneric
{

    protected:

        //! Temperature of surface elements from which radiation is found.
        RRVector surfaceTemperature;
        //! Heat absorbed by elements without the emitted one, per area.
        RRVector elementRadiativeHeat;
        //! Heat absorbed by patches without the emitted one, per area.
        RRVector patchHeat;
        //! View-factor matrix.
        RViewFactorMatrix viewFactorMatrix;
        //! Patch emissivity.
        RRVector patchEmissivity;
        //! Radiation which patches would emit if they were black.
        RRVector patchEmission;
        //! Radiation which surroundings of patches emit.
        RRVector patchAmbientEmission;
        //! Emission subtracted from radiosity in the matrix system.
        double referenceEmission;
        //! Relative size of the last change of patch heat, or negative if there is nothing to compare with.
        double cvgQ;

    public:

        //! Shared data key of the temperature of surface elements from which radiation was found.
        static const QString surfaceTemperatureKey;

        //! Constructor.
        explicit RSolverRadiativeHeat(RModel *pModel, const QString &modelFileName, const QString &convergenceFileName, RSolverSharedData &sharedData);

        //! Destructor.
        ~RSolverRadiativeHeat();

        //! Check if solver has converged.
        bool hasConverged() const override;

    protected:

        //! Find temperature scale.
        double findTemperatureScale() const;

        //! Initialize solver.
        void initialize() override;

        //! Update scales.
        void updateScales() override;

        //! Recover previously computed results.
        void recover() override;

        //! Store shared data.
        void storeSharedData() override;

        //! Find temperature of surface elements. It is the last computed one, if there is any, and prescribed
        //! temperature.
        void findSurfaceTemperature();

        //! Prepare view-factors.
        void prepareViewFactors();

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

        //! Check if view-factor header correspond with input.
        bool checkViewFactorHeader(const RViewFactorMatrixHeader &viewFactorMatrixHeader) const;

};

#endif // RSOLVERRADIATIVEHEAT_H
