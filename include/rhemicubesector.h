#ifndef RHEMICUBESECTOR_H
#define RHEMICUBESECTOR_H

#include <array>
#include <vector>

#include <rml_model.h>
#include <rml_triangle.h>

#include "rhemicubepixel.h"

typedef enum _RHemiCubeSectorType
{
    R_HEMICUBE_SECTOR_FRONT_NORTH_EAST = 0,
    R_HEMICUBE_SECTOR_FRONT_NORTH_WEST,
    R_HEMICUBE_SECTOR_FRONT_SOUTH_EAST,
    R_HEMICUBE_SECTOR_FRONT_SOUTH_WEST,
    R_HEMICUBE_SECTOR_EAST_NORTH,
    R_HEMICUBE_SECTOR_EAST_SOUTH,
    R_HEMICUBE_SECTOR_WEST_NORTH,
    R_HEMICUBE_SECTOR_WEST_SOUTH,
    R_HEMICUBE_SECTOR_NORTH_EAST,
    R_HEMICUBE_SECTOR_NORTH_WEST,
    R_HEMICUBE_SECTOR_SOUTH_EAST,
    R_HEMICUBE_SECTOR_SOUTH_WEST,
    R_HEMICUBE_SECTOR_N_TYPES
} RHemiCubeSectorType;

class RHemiCubeSector
{

    protected:

        //! Vector which needs no allocation, rays are traced with it.
        typedef std::array<double,3> Vector;

        //! Normals of planes which go through the eye and the sides of the sector, they point inside.
        std::vector<Vector> sideNormals;
        //! Resolution.
        uint resolution;
        //! Eye position.
        RR3Vector eyePosition;
        //! Eye direction.
        RR3Vector eyeDirection;
        //! Pixels.
        std::vector<RHemiCubePixel> pixels;

    private:

        //! Internal initialization function.
        void _init(const RHemiCubeSector *pHemiCubeSector = nullptr);

    public:

        //! Constructor.
        RHemiCubeSector(const RR3Vector &eyePosition,
                        const RR3Vector &eyeDirection,
                        uint resolution,
                        uint iSubIndex,
                        uint jSubIndex,
                        uint nSubIndexes,
                        double size,
                        RHemiCubeSectorType type);

        //! Copy constructor.
        RHemiCubeSector(const RHemiCubeSector &hemiCubeSector);

        //! Destructor.
        ~RHemiCubeSector();

        //! Assignment operator.
        RHemiCubeSector &operator =(const RHemiCubeSector &hemiCubeSector);

        //! Return size of the sector.
        uint getSize() const;

        //! Return const reference to pixel at given position.
        const RHemiCubePixel &getPixel(uint position) const;

        //! Return reference to pixel at given position.
        RHemiCubePixel &getPixel(uint position);

        //! Ray-trace triangle.
        //! Visible part of the triangle will be stored in the segment pixels.
        void rayTraceTriangle(const RTriangle &triangle, uint color);

    private:

        //! Return false if a triangle given by positions of its nodes relative to the eye is surely
        //! outside of the sector.
        bool testVisibility(const Vector &a, const Vector &b, const Vector &c) const;

        //! Return position relative to the eye.
        Vector findEyeVector(const RR3Vector &position) const;

        //! Return dot product.
        static double dot(const Vector &a, const Vector &b);

        //! Return cross product.
        static Vector cross(const Vector &a, const Vector &b);

        //! Generate pixel set.
        void generate(uint resolution,
                      uint iSubIndex,
                      uint jSubIndex,
                      uint nSubIndexes,
                      double size,
                      RHemiCubeSectorType type);

        //! Return normals of planes at the sides of the sector.
        std::vector<Vector> findSideNormals() const;

};

#endif // RHEMICUBESECTOR_H
