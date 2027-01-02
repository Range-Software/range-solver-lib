#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include <rbl_error.h>

#include "rfluidpair.h"

RFluidPair::RFluidPair()
    : volumes{0,0}
{

}

//! Return true if the property has the same value at every temperature both materials have it at.
static bool findSameProperty(const RMaterial &material1, const RMaterial &material2, RMaterialProperty::Type propertyType)
{
    for (const RMaterial *pMaterial : { &material1, &material2 })
    {
        const uint position = pMaterial->findPosition(propertyType);
        if (position == pMaterial->size())
        {
            continue;
        }
        const RMaterialProperty &property = pMaterial->get(position);
        for (uint i=0;i<property.size();i++)
        {
            if (RFluidPair::findMaterialValue(material1,propertyType,property.getKey(i)) !=
                RFluidPair::findMaterialValue(material2,propertyType,property.getKey(i)))
            {
                return false;
            }
        }
    }
    return true;
}

void RFluidPair::find(const RModel &rModel, const RBVector &computableElements)
{
    std::vector<RMaterialProperty::Type> propertyTypes = { RMaterialProperty::Density, RMaterialProperty::DynamicViscosity };
    const bool heat = (rModel.getProblemTaskTree().getProblemTypeMask() & R_PROBLEM_FLUID_HEAT);
    if (heat)
    {
        propertyTypes.push_back(RMaterialProperty::HeatCapacity);
        propertyTypes.push_back(RMaterialProperty::ThermalConductivity);
    }

    std::vector<uint> fluids;
    std::vector<uint> volumeFluids(rModel.getNVolumes(),RConstants::eod);
    for (uint i=0;i<rModel.getNVolumes();i++)
    {
        const RVolume &rVolume = rModel.getVolume(i);
        if (rVolume.size() == 0 || !computableElements[rVolume.get(0)])
        {
            continue;
        }
        const RMaterial &material = rVolume.getMaterial();
        for (RMaterialProperty::Type propertyType : propertyTypes)
        {
            if (material.findPosition(propertyType) == material.size())
            {
                throw RError(RError::Type::Application,R_ERROR_REF,
                             "Material of volume \'%s\' has no property \'%s\'.",
                             rVolume.getName().toUtf8().constData(),
                             RMaterialProperty::getName(propertyType).toUtf8().constData());
            }
        }
        uint position = 0;
        while (position < fluids.size())
        {
            const RMaterial &other = rModel.getVolume(fluids[position]).getMaterial();
            if (std::all_of(propertyTypes.begin(),propertyTypes.end(),[&](RMaterialProperty::Type propertyType)
                            { return findSameProperty(material,other,propertyType); }))
            {
                break;
            }
            position++;
        }
        if (position == fluids.size())
        {
            fluids.push_back(i);
        }
        volumeFluids[i] = position;
    }
    if (fluids.size() != 2)
    {
        throw RError(RError::Type::Application,R_ERROR_REF,
                     "Interface can be tracked only between two fluids, but volumes of the model have %u.",uint(fluids.size()));
    }

    // Always compared at the same temperature, so that fluids do not change places.
    const double temperature = RVariable::getInitValue(R_VARIABLE_TEMPERATURE);
    const double density1 = RFluidPair::findMaterialValue(rModel.getVolume(fluids[0]).getMaterial(),RMaterialProperty::Density,temperature);
    const double density2 = RFluidPair::findMaterialValue(rModel.getVolume(fluids[1]).getMaterial(),RMaterialProperty::Density,temperature);
    const uint denser = (density1 >= density2) ? 0 : 1;
    this->volumes[0] = fluids[denser];
    this->volumes[1] = fluids[1-denser];

    this->elementFraction.resize(rModel.getNElements());
    this->elementFraction.fill(0.0);
    for (uint i=0;i<rModel.getNVolumes();i++)
    {
        const RVolume &rVolume = rModel.getVolume(i);
        for (uint j=0;j<rVolume.size();j++)
        {
            this->elementFraction[rVolume.get(j)] = (volumeFluids[i] == denser) ? 1.0 : 0.0;
        }
    }
}

const RMaterial &RFluidPair::getDenser(const RModel &rModel) const
{
    return rModel.getVolume(this->volumes[0]).getMaterial();
}

const RMaterial &RFluidPair::getLighter(const RModel &rModel) const
{
    return rModel.getVolume(this->volumes[1]).getMaterial();
}

double RFluidPair::findMaterialValue(const RMaterial &material, RMaterialProperty::Type propertyType, double temperature)
{
    const uint position = material.findPosition(propertyType);
    return (position == material.size()) ? 0.0 : material.get(position).get(temperature);
}

double RFluidPair::findInterfaceDistance(double fraction)
{
    const double f = std::clamp(fraction,1.0e-6,1.0-1.0e-6);
    return std::log(f / (1.0 - f));
}

void RFluidPair::findSharpFraction(const RModel &rModel, const RBVector &computableElements, const RRVector &nodeFraction, RRVector &sharpFraction)
{
    const uint nn = rModel.getNNodes();

    // Nodes which have the first or the second fluid not more than two elements away.
    std::array<RBVector,2> near;
    for (uint fluid=0;fluid<2;fluid++)
    {
        near[fluid].resize(nn);
        for (uint i=0;i<nn;i++)
        {
            near[fluid][i] = ((nodeFraction[i] >= 0.5) == (fluid == 0));
        }
        for (uint ring=0;ring<2;ring++)
        {
            const RBVector inner(near[fluid]);
            for (uint i=0;i<rModel.getNElements();i++)
            {
                const RElement &rElement = rModel.getElement(i);
                if (!computableElements[i] || !R_ELEMENT_TYPE_IS_VOLUME(rElement.getType()))
                {
                    continue;
                }
                bool found = false;
                for (uint j=0;j<rElement.size();j++)
                {
                    found = found || inner[rElement.getNodeId(j)];
                }
                for (uint j=0;found && j<rElement.size();j++)
                {
                    near[fluid][rElement.getNodeId(j)] = true;
                }
            }
        }
    }

    sharpFraction.resize(nn);
    for (uint i=0;i<nn;i++)
    {
        if (near[0][i] && near[1][i])
        {
            sharpFraction[i] = (nodeFraction[i] >= 0.5) ? 1.0 : 0.0;
        }
        else
        {
            // There is no interface, but there may be a film or a splash thinner than an
            // element. It has to keep its weight.
            sharpFraction[i] = nodeFraction[i];
        }
    }
}

RFluidPair::Share RFluidPair::findShare(const RElement &rElement,
                                        const RElementShapeDerivation &shapeDerivation,
                                        const RRVector &nodeFraction,
                                        const RRVector &sharpFraction)
{
    Share share = { false, 0.0, 0.0, RR3Vector(0.0,0.0,0.0) };

    // Nodes of the denser fluid go first.
    std::array<double,4> distance;
    for (uint i=0;i<4;i++)
    {
        distance[i] = RFluidPair::findInterfaceDistance(nodeFraction[rElement.getNodeId(i)]);
        share.volume += 0.25 * sharpFraction[rElement.getNodeId(i)];
        for (uint j=0;j<3;j++)
        {
            share.normal[j] += shapeDerivation.getDerivative(0)[i][j] * distance[i];
        }
    }
    share.height = share.volume;
    std::sort(distance.begin(),distance.end(),std::greater<double>());

    const uint n = uint(std::count_if(distance.begin(),distance.end(),[](double d) { return d >= 0.0; }));
    if (n == 0 || n == 4)
    {
        return share;
    }

    share.divided = true;
    share.normal.normalize();
    share.height = distance[0] / (distance[0] - distance[3]);

    // Part of the way from a node of the denser fluid to one of the lighter fluid.
    const auto part = [&distance](uint i, uint j) { return distance[i] / (distance[i] - distance[j]); };
    if (n == 1)
    {
        share.volume = part(0,1) * part(0,2) * part(0,3);
    }
    else if (n == 3)
    {
        share.volume = 1.0 - (1.0 - part(0,3)) * (1.0 - part(1,3)) * (1.0 - part(2,3));
    }
    else
    {
        share.volume = part(0,2) * part(0,3) + part(0,2) * part(1,3) * (1.0 - part(0,3)) + (1.0 - part(0,2)) * part(1,2) * part(1,3);
    }
    return share;
}
