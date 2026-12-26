#ifndef SMESH_SSMIXED_GRAPH_HPP
#define SMESH_SSMIXED_GRAPH_HPP

#include "smesh_base.hpp"
#include "smesh_cut_quad.hpp"
#include "smesh_elem_type.hpp"
#include "smesh_types.hpp"

#include <stddef.h>

namespace smesh {

/// Where triangles of other elements lie on quadrilateral sides, from the half-face tables.
template <typename idx_t>
int ssmixed_hex_dominant_cut_quads(
        const ptrdiff_t                                                               n_blocks,
        const enum ElemType *const                                                    block_types,
        const ptrdiff_t *const                                                        n_elements,
        const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT *const SMESH_RESTRICT m_elements,
        const element_idx_t *const *const                                             hft,
        CutQuads                                                                     &cut);

/// Mesh-wide unique SS numbering for blocks of HEX8, TET4, WEDGE6 and PYRAMID5. Elements that meet at an
/// edge or a side have the same ids there, also where two triangles meet a quadrilateral (`cut`). The ids
/// inside the elements stay family-local.
template <typename idx_t>
int ssmixed_hex_dominant_generate_elements_blocks(
        const int                                                                     L,
        const ptrdiff_t                                                               n_blocks,
        const enum ElemType *const                                                    block_types,
        const ptrdiff_t *const                                                        n_elements,
        const ptrdiff_t                                                               m_nnodes,
        const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT *const SMESH_RESTRICT m_elements,
        idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT *const SMESH_RESTRICT       elements,
        const element_idx_t *const *const                                             hft,
        const block_idx_t *const *const                                               hnbb,
        const CutQuads                                                               &cut,
        ptrdiff_t                                                                    *n_unique_nodes_out,
        ptrdiff_t                                                                    *interior_start_out);

/// Puts the nodes of the cut sides on the triangles, after the points of all the elements: a side that is
/// not a parallelogram has them elsewhere.
template <typename idx_t, typename geom_t>
void ssmixed_hex_dominant_cut_points(
        const int                                                                     L,
        const ptrdiff_t                                                               n_blocks,
        const enum ElemType *const                                                    block_types,
        const ptrdiff_t *const                                                        n_elements,
        const idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT *const SMESH_RESTRICT elements,
        const CutQuads                                                               &cut,
        const geom_t *const SMESH_RESTRICT *const SMESH_RESTRICT                      macro_p,
        geom_t *const SMESH_RESTRICT *const SMESH_RESTRICT                            p);

template <typename idx_t>
int ssmixed_hex_dominant_hierarchical_renumbering_blocks(
        const int                                                                     L,
        const int                                                                     nlevels,
        int *const                                                                    levels,
        const ptrdiff_t                                                               n_blocks,
        const enum ElemType *const                                                    block_types,
        const ptrdiff_t *const                                                        n_elements,
        const ptrdiff_t                                                               nnodes,
        idx_t *const SMESH_RESTRICT *const SMESH_RESTRICT *const SMESH_RESTRICT       elements,
        idx_t *const SMESH_RESTRICT                                                   node_mapping,
        const bool                                                                    preserve_corner_ordering);

}  // namespace smesh

#endif
