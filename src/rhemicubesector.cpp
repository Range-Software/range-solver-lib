#include <cmath>

#include "rhemicubesector.h"

void RHemiCubeSector::_init(const RHemiCubeSector *pHemiCubeSector)
{
    if (pHemiCubeSector)
    {
        this->sideNormals = pHemiCubeSector->sideNormals;
        this->resolution = pHemiCubeSector->resolution;
        this->eyePosition = pHemiCubeSector->eyePosition;
        this->eyeDirection = pHemiCubeSector->eyeDirection;
        this->pixels = pHemiCubeSector->pixels;
    }
}

RHemiCubeSector::RHemiCubeSector(const RR3Vector &eyePosition,
                                 const RR3Vector &eyeDirection,
                                 uint resolution, uint iSubIndex, uint jSubIndex, uint nSubIndexes,
                                 double size,
                                 RHemiCubeSectorType type)
    : resolution(resolution)
    , eyePosition(eyePosition)
    , eyeDirection(eyeDirection)
{
    this->_init();
    uint sectorSize = resolution * resolution;
    this->pixels.resize(sectorSize);
    this->generate(resolution,iSubIndex,jSubIndex,nSubIndexes,size,type);
    this->sideNormals = this->findSideNormals();
}

RHemiCubeSector::RHemiCubeSector(const RHemiCubeSector &hemiCubeSector)
{
    this->_init(&hemiCubeSector);
}

RHemiCubeSector::~RHemiCubeSector()
{
}

RHemiCubeSector &RHemiCubeSector::operator =(const RHemiCubeSector &hemiCubeSector)
{
    this->_init(&hemiCubeSector);
    return (*this);
}

uint RHemiCubeSector::getSize() const
{
    return uint(this->pixels.size());
}

const RHemiCubePixel &RHemiCubeSector::getPixel(uint position) const
{
    return this->pixels[position];
}

RHemiCubePixel &RHemiCubeSector::getPixel(uint position)
{
    return this->pixels[position];
}

void RHemiCubeSector::rayTraceTriangle(const RTriangle &triangle, uint color)
{
    // Nodes relative to the eye.
    const Vector a = this->findEyeVector(triangle.getNode1().toVector());
    const Vector b = this->findEyeVector(triangle.getNode2().toVector());
    const Vector c = this->findEyeVector(triangle.getNode3().toVector());

    if (!this->testVisibility(a,b,c))
    {
        return;
    }

    // Normals of planes which go through the eye and the edges. A ray hits the triangle if it is on the
    // same side of all three, which holds also for a triangle reaching behind the eye. Two triangles with
    // a common edge share its plane, so there is no gap between them.
    const Vector ab = cross(a,b);
    const Vector bc = cross(b,c);
    const Vector ca = cross(c,a);

    // Distance of the eye from the plane of the triangle, multiplied by the length of its normal. It is
    // negative if the triangle faces the eye.
    const double distance = dot(a,bc);
    if (distance >= -RConstants::eps * std::sqrt(dot(a,a) * dot(b,b) * dot(c,c)))
    {
        return;
    }

    const Vector normal = { ab[0] + bc[0] + ca[0], ab[1] + bc[1] + ca[1], ab[2] + bc[2] + ca[2] };

    for (uint i=0;i<this->resolution;i++)
    {
        bool found = false;

        for (uint j=0;j<this->resolution;j++)
        {
            RHemiCubePixel &rPixel = this->pixels[i * this->resolution + j];
            const Vector ray = this->findEyeVector(rPixel.getPosition());
            const double d = dot(ray,normal);

            if (d >= 0.0 || dot(ray,ab) > 0.0 || dot(ray,bc) > 0.0 || dot(ray,ca) > 0.0)
            {
                if (found)
                {
                    // No need to continue with current row. Triangle has already ended.
                    break;
                }
                continue;
            }
            found = true;

            // Depth is a multiple of the distance between the eye and the pixel.
            const double depth = distance / d;
            if (rPixel.getColor() == RConstants::eod || depth < rPixel.getDepth())
            {
                rPixel.setDepth(depth);
                rPixel.setColor(color);
            }
        }
    }
}

RHemiCubeSector::Vector RHemiCubeSector::findEyeVector(const RR3Vector &position) const
{
    return { position[0] - this->eyePosition[0], position[1] - this->eyePosition[1], position[2] - this->eyePosition[2] };
}

double RHemiCubeSector::dot(const Vector &a, const Vector &b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

RHemiCubeSector::Vector RHemiCubeSector::cross(const Vector &a, const Vector &b)
{
    return { a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0] };
}

bool RHemiCubeSector::testVisibility(const Vector &a, const Vector &b, const Vector &c) const
{
    // Rays of the sector fill a pyramid with its top in the eye. The triangle can not be hit if it is whole
    // behind one of its sides. Normals have unit length.
    const double tolerance = -RConstants::eps * std::sqrt(dot(a,a) + dot(b,b) + dot(c,c));
    for (const Vector &rNormal : this->sideNormals)
    {
        if (dot(a,rNormal) < tolerance && dot(b,rNormal) < tolerance && dot(c,rNormal) < tolerance)
        {
            return false;
        }
    }
    return true;
}

void RHemiCubeSector::generate(uint resolution, uint iSubIndex, uint jSubIndex, uint nSubIndexes, double size, RHemiCubeSectorType type)
{
    double si,sj,sk;
    double x(0.0),y(0.0),z(0.0);

    RRMatrix R;
    this->eyeDirection.findRotationMatrix(R);

    RR3Vector v;

    uint totalResolution = resolution * nSubIndexes;

    for (uint i=0;i<resolution;i++)
    {
        for (uint j=0;j<resolution;j++)
        {
            // Rays go through centers of pixels.
            si = (double(i+iSubIndex*resolution) + 0.5) * size / double(totalResolution);
            sj = (double(j+jSubIndex*resolution) + 0.5) * size / double(totalResolution);
            sk = size;

            if (type == R_HEMICUBE_SECTOR_FRONT_NORTH_EAST)
            {
                x = sk;
                y = si;
                z = sj;
            }
            else if (type == R_HEMICUBE_SECTOR_FRONT_NORTH_WEST)
            {
                x = sk;
                y = -si;
                z = sj;
            }
            else if (type == R_HEMICUBE_SECTOR_FRONT_SOUTH_EAST)
            {
                x = sk;
                y = si;
                z = -sj;
            }
            else if (type == R_HEMICUBE_SECTOR_FRONT_SOUTH_WEST)
            {
                x = sk;
                y = -si;
                z = -sj;
            }
            else if (type == R_HEMICUBE_SECTOR_EAST_NORTH)
            {
                x = si;
                y = sk;
                z = sj;
            }
            else if (type == R_HEMICUBE_SECTOR_EAST_SOUTH)
            {
                x = si;
                y = sk;
                z = -sj;
            }
            else if (type == R_HEMICUBE_SECTOR_WEST_NORTH)
            {
                x = si;
                y = -sk;
                z = sj;
            }
            else if (type == R_HEMICUBE_SECTOR_WEST_SOUTH)
            {
                x = si;
                y = -sk;
                z = -sj;
            }
            else if (type == R_HEMICUBE_SECTOR_NORTH_EAST)
            {
                x = si;
                y = sj;
                z = sk;
            }
            else if (type == R_HEMICUBE_SECTOR_NORTH_WEST)
            {
                x = si;
                y = -sj;
                z = sk;
            }
            else if (type == R_HEMICUBE_SECTOR_SOUTH_EAST)
            {
                x = si;
                y = sj;
                z = -sk;
            }
            else if (type == R_HEMICUBE_SECTOR_SOUTH_WEST)
            {
                x = si;
                y = -sj;
                z = -sk;
            }

            double weight = x / (RConstants::pi * std::pow(x*x+y*y+z*z,2));
            RRMatrix::mlt(R,RR3Vector(x,y,z),v);
            v[0] += this->eyePosition[0];
            v[1] += this->eyePosition[1];
            v[2] += this->eyePosition[2];
            this->pixels[i*resolution+j].setPosition(v);
            this->pixels[i*resolution+j].setWeight(weight);
        }
    }
}

std::vector<RHemiCubeSector::Vector> RHemiCubeSector::findSideNormals() const
{
    const uint corners[4] = { 0,
                              this->resolution - 1,
                              this->resolution * this->resolution - 1,
                              this->resolution * (this->resolution - 1) };
    const Vector diagonal1 = this->findEyeVector(this->pixels[corners[0]].getPosition());
    const Vector diagonal2 = this->findEyeVector(this->pixels[corners[2]].getPosition());
    const Vector center = { diagonal1[0] + diagonal2[0], diagonal1[1] + diagonal2[1], diagonal1[2] + diagonal2[2] };

    std::vector<Vector> normals;
    for (uint i=0;i<4;i++)
    {
        Vector normal = cross(this->findEyeVector(this->pixels[corners[i]].getPosition()),
                              this->findEyeVector(this->pixels[corners[(i+1)%4]].getPosition()));
        // Sectors on opposite sides are mirrored.
        const double length = std::copysign(std::sqrt(dot(normal,normal)),dot(normal,center));
        if (length == 0.0)
        {
            continue;
        }
        for (double &rValue : normal)
        {
            rValue /= length;
        }
        normals.push_back(normal);
    }

    return normals;
}
