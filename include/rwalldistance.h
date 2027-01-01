#ifndef RWALLDISTANCE_H
#define RWALLDISTANCE_H

#include <vector>

#include <rbl_r3vector.h>

//! Finds distance of a point to the nearest wall.
//! Walls are triangles. A triangle with coincident vertices represents a line
//! or a point. Triangles are held in a tree of bounding boxes, so that a query
//! visits only the ones which can be the nearest.
class RWallDistance
{

    protected:

        typedef struct _Triangle
        {
            RR3Vector v[3];
        } Triangle;

        typedef struct _TreeNode
        {
            //! Bounding box.
            double min[3];
            double max[3];
            //! First triangle of a leaf, or first child of a branch. The second
            //! child follows the first one.
            uint first;
            //! Number of triangles in a leaf, zero for a branch.
            uint count;
        } TreeNode;

        //! Wall triangles, ordered by the tree.
        std::vector<Triangle> triangles;
        //! Tree nodes, the first one is the root.
        std::vector<TreeNode> treeNodes;

    public:

        //! Constructor.
        RWallDistance();

        //! Remove all walls.
        void clear();

        //! Add wall triangle. The tree must be built again afterwards.
        void addTriangle(const RR3Vector &v1, const RR3Vector &v2, const RR3Vector &v3);

        //! Return true if there are no walls.
        bool isEmpty() const;

        //! Build tree from added triangles.
        void build();

        //! Return distance to the nearest wall. Infinity is returned if there
        //! are no walls. Can be called from several threads at once.
        double findDistance(const RR3Vector &position) const;

        //! Return squared distance of a point to a triangle.
        static double findSquaredDistance(const RR3Vector &position, const RR3Vector &v1, const RR3Vector &v2, const RR3Vector &v3);

    protected:

        //! Set bounding box of a tree node and split it if it is too large.
        void buildTreeNode(uint nodeID, uint first, uint count);

        //! Return squared distance of a point to the bounding box of a tree node.
        static double findSquaredDistance(const RR3Vector &position, const TreeNode &treeNode);

};

#endif // RWALLDISTANCE_H
