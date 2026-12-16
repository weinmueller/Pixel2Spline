#pragma once

#include "quadlayout.h"

#include <utility>
#include <vector>

namespace p2s
{

/// Block of the base complex: a structured grid of layout quads, one tensor-product patch.
struct Block
{
    std::vector<std::vector<int>> grid;  ///< (k+1) x (l+1) layout vertex ids; grid[i][j], i along u, j along v, counter-clockwise
    std::vector<int>              quads; ///< layout quads of the block

    int k() const { return static_cast<int>(grid.size()) - 1; }
    int l() const { return static_cast<int>(grid.front().size()) - 1; }
    /// Side s (0 south, 1 east, 2 north, 3 west) as a vertex chain in parametric direction
    /// (south, north: increasing i; east, west: increasing j).
    std::vector<int> side(int s) const;
};

/// Base complex of the layout. Separatrices start along every interior edge of a singular vertex
/// (interior valence != 4; boundary valence != 3 or a detected corner, corners[l]: loop indices of loop l)
/// and of every seed edge (both directions), run straight through regular interior vertices and stop at
/// the boundary or a singular vertex. Separatrix and boundary edges split the quads into blocks. A block
/// that is no simple grid (closed strip, seam, side half on the boundary) is cut along its middle chord;
/// if that does not help, its quads become blocks of their own.
std::vector<Block> buildBlocks(const QuadLayout & layout, const std::vector<std::vector<int>> & corners,
                               const std::vector<std::pair<int, int>> & seeds = {});

/// Edge on the middle grid line of the longer block direction; false for a 1 x 1 block.
bool middleChord(const Block & b, std::pair<int, int> & edge);

} // namespace p2s
