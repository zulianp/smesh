#ifndef SMESH_FAMILY_INTERFACE_HPP
#define SMESH_FAMILY_INTERFACE_HPP

#include "smesh_base.hpp"
#include "smesh_buffer.hpp"
#include "smesh_forward_declarations.hpp"
#include "smesh_types.hpp"

#include <memory>

namespace smesh {

    /// The nodes that blocks of different element families share, in the finer mesh of a prolongation.
    /// Where triangles lie on a quadrilateral, the families interpolate differently. A prolongation
    /// assigns: each block writes its elements' values over those of the blocks before it. For these nodes
    /// it takes the mean over the elements instead, as Restrict, its transpose, does.
    class FamilyInterface {
    public:
        /// nullptr where all blocks are of one family
        static std::shared_ptr<FamilyInterface> create(const std::shared_ptr<Mesh> &mesh);

        ptrdiff_t n_nodes() const { return nodes_->size(); }

        /// By every thread of a parallel region, for each block in order, right after it has written
        /// `values`; `sums` holds n_nodes() * block_size entries.
        template <typename T>
        void team_add(const size_t block, const int block_size, const T *const values, T *const sums) const {
            const idx_t *const nodes = nodes_->data();
            const i32 *const   count = counts_->data()[block];
            const ptrdiff_t    n     = n_nodes();
#pragma omp for
            for (ptrdiff_t i = 0; i < n; ++i) {
                for (int d = 0; d < block_size; ++d) {
                    const T before           = block == 0 ? T(0) : sums[i * block_size + d];
                    // Where the block has no element it has not written a value
                    sums[i * block_size + d] = count[i] ? before + count[i] * values[ptrdiff_t(nodes[i]) * block_size + d] : before;
                }
            }
        }

        /// By every thread, after the last block
        template <typename T>
        void team_mean(const int block_size, const T *const sums, T *const values) const {
            const idx_t *const nodes = nodes_->data();
            const i32 *const   total = total_->data();
            const ptrdiff_t    n     = n_nodes();
#pragma omp for
            for (ptrdiff_t i = 0; i < n; ++i) {
                for (int d = 0; d < block_size; ++d) {
                    values[ptrdiff_t(nodes[i]) * block_size + d] = sums[i * block_size + d] / total[i];
                }
            }
        }

    private:
        SharedBuffer<idx_t> nodes_;
        SharedBuffer<i32 *> counts_;  // per block, its elements at each node
        SharedBuffer<i32>   total_;
    };

}  // namespace smesh

#endif  // SMESH_FAMILY_INTERFACE_HPP
