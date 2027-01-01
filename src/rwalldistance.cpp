#include <algorithm>
#include <cmath>
#include <limits>

#include "rwalldistance.h"

//! Largest number of triangles in a leaf of the tree.
static const uint maxLeafSize = 4;

static double dotProduct(const RR3Vector &a, const RR3Vector &b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static RR3Vector difference(const RR3Vector &a, const RR3Vector &b)
{
    return RR3Vector(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
}

//! Squared distance of a point to a line segment, which can have zero length.
static double findSegmentSquaredDistance(const RR3Vector &position, const RR3Vector &v1, const RR3Vector &v2)
{
    const RR3Vector d(difference(v2,v1));
    const RR3Vector r(difference(position,v1));
    const double d2 = dotProduct(d,d);
    const double t = (d2 > 0.0) ? std::min(std::max(dotProduct(r,d) / d2,0.0),1.0) : 0.0;
    const RR3Vector e(r[0]-t*d[0],r[1]-t*d[1],r[2]-t*d[2]);
    return dotProduct(e,e);
}

RWallDistance::RWallDistance()
{

}

void RWallDistance::clear()
{
    this->triangles.clear();
    this->treeNodes.clear();
}

void RWallDistance::addTriangle(const RR3Vector &v1, const RR3Vector &v2, const RR3Vector &v3)
{
    this->triangles.push_back(Triangle{{v1,v2,v3}});
}

bool RWallDistance::isEmpty() const
{
    return this->triangles.empty();
}

void RWallDistance::build()
{
    this->treeNodes.clear();
    if (this->triangles.empty())
    {
        return;
    }
    this->treeNodes.reserve(this->triangles.size());
    this->treeNodes.push_back(TreeNode());
    this->buildTreeNode(0,0,uint(this->triangles.size()));
}

double RWallDistance::findDistance(const RR3Vector &position) const
{
    double nearest = std::numeric_limits<double>::infinity();
    if (this->treeNodes.empty())
    {
        return nearest;
    }

    std::vector<uint> stack;
    stack.push_back(0);
    while (!stack.empty())
    {
        const TreeNode &treeNode = this->treeNodes[stack.back()];
        stack.pop_back();

        if (RWallDistance::findSquaredDistance(position,treeNode) >= nearest)
        {
            continue;
        }
        if (treeNode.count > 0)
        {
            for (uint i=treeNode.first;i<treeNode.first+treeNode.count;i++)
            {
                const Triangle &t = this->triangles[i];
                nearest = std::min(nearest,RWallDistance::findSquaredDistance(position,t.v[0],t.v[1],t.v[2]));
            }
            continue;
        }

        // The closer child is visited first - it is on the top of the stack.
        uint closer = treeNode.first;
        uint farther = treeNode.first + 1;
        if (RWallDistance::findSquaredDistance(position,this->treeNodes[farther]) <
            RWallDistance::findSquaredDistance(position,this->treeNodes[closer]))
        {
            std::swap(closer,farther);
        }
        stack.push_back(farther);
        stack.push_back(closer);
    }

    return std::sqrt(nearest);
}

double RWallDistance::findSquaredDistance(const RR3Vector &position, const RR3Vector &v1, const RR3Vector &v2, const RR3Vector &v3)
{
    const RR3Vector a(difference(v2,v1));
    const RR3Vector b(difference(v3,v1));
    const RR3Vector r(difference(position,v1));

    const double aa = dotProduct(a,a);
    const double ab = dotProduct(a,b);
    const double bb = dotProduct(b,b);
    const double ra = dotProduct(r,a);
    const double rb = dotProduct(r,b);
    const double det = aa*bb - ab*ab;

    // Projection inside of the triangle. Skipped for triangles which are lines
    // or points, the edges cover these.
    if (det > 1.0e-12*aa*bb)
    {
        const double s = (bb*ra - ab*rb) / det;
        const double t = (aa*rb - ab*ra) / det;
        if (s >= 0.0 && t >= 0.0 && s + t <= 1.0)
        {
            const RR3Vector e(r[0]-s*a[0]-t*b[0],r[1]-s*a[1]-t*b[1],r[2]-s*a[2]-t*b[2]);
            return dotProduct(e,e);
        }
    }

    return std::min(findSegmentSquaredDistance(position,v1,v2),
                    std::min(findSegmentSquaredDistance(position,v2,v3),
                             findSegmentSquaredDistance(position,v3,v1)));
}

void RWallDistance::buildTreeNode(uint nodeID, uint first, uint count)
{
    TreeNode treeNode;
    for (uint k=0;k<3;k++)
    {
        treeNode.min[k] = std::numeric_limits<double>::infinity();
        treeNode.max[k] = -std::numeric_limits<double>::infinity();
        for (uint i=first;i<first+count;i++)
        {
            for (uint j=0;j<3;j++)
            {
                treeNode.min[k] = std::min(treeNode.min[k],this->triangles[i].v[j][k]);
                treeNode.max[k] = std::max(treeNode.max[k],this->triangles[i].v[j][k]);
            }
        }
    }
    treeNode.first = first;
    treeNode.count = count;

    if (count > maxLeafSize)
    {
        // Split in the middle of the triangles along the longest side.
        uint axis = 0;
        for (uint k=1;k<3;k++)
        {
            if (treeNode.max[k] - treeNode.min[k] > treeNode.max[axis] - treeNode.min[axis])
            {
                axis = k;
            }
        }
        const uint half = count / 2;
        std::nth_element(this->triangles.begin()+first,
                         this->triangles.begin()+first+half,
                         this->triangles.begin()+first+count,
                         [axis](const Triangle &l, const Triangle &r)
                         {
                             return l.v[0][axis] + l.v[1][axis] + l.v[2][axis] < r.v[0][axis] + r.v[1][axis] + r.v[2][axis];
                         });

        const uint child = uint(this->treeNodes.size());
        this->treeNodes.push_back(TreeNode());
        this->treeNodes.push_back(TreeNode());
        this->buildTreeNode(child,first,half);
        this->buildTreeNode(child+1,first+half,count-half);

        treeNode.first = child;
        treeNode.count = 0;
    }

    this->treeNodes[nodeID] = treeNode;
}

double RWallDistance::findSquaredDistance(const RR3Vector &position, const TreeNode &treeNode)
{
    double distance = 0.0;
    for (uint k=0;k<3;k++)
    {
        const double d = std::max(std::max(treeNode.min[k] - position[k],position[k] - treeNode.max[k]),0.0);
        distance += d*d;
    }
    return distance;
}
