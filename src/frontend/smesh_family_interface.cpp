#include "smesh_family_interface.hpp"

#include "smesh_mesh.hpp"
#include "smesh_semistructured.hpp"

namespace smesh {

    std::shared_ptr<FamilyInterface> FamilyInterface::create(const std::shared_ptr<Mesh> &mesh) {
        const auto family = [&](const size_t b) {
            const enum ElemType type = mesh->element_type(static_cast<block_idx_t>(b));
            return is_semistructured_type(type) ? ss_source_family(type) : type;
        };
        const size_t n_blocks = mesh->n_blocks();
        bool         mixed    = false;
        for (size_t b = 1; b < n_blocks; ++b) {
            mixed |= family(b) != family(0);
        }
        if (!mixed) {
            return nullptr;
        }

        // The first family at each node, and whether there is another
        const ptrdiff_t n_mesh_nodes = mesh->n_nodes();
        auto            first        = create_host_buffer<int>(n_mesh_nodes);
        auto            position     = create_host_buffer<idx_t>(n_mesh_nodes);
        ptrdiff_t       n            = 0;
        for (size_t b = 0; b < n_blocks; ++b) {
            const auto block = mesh->block(b);
            const int  id    = static_cast<int>(family(b)) + 1;
            for (int d = 0; d < block->n_nodes_per_element(); ++d) {
                const idx_t *const row = block->elements()->data()[d];
                for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                    int &seen = first->data()[row[e]];
                    if (seen == 0) {
                        seen = id;
                    } else if (seen != id && !position->data()[row[e]]) {
                        position->data()[row[e]] = static_cast<idx_t>(++n);
                    }
                }
            }
        }

        auto ret     = std::make_shared<FamilyInterface>();
        ret->nodes_  = create_host_buffer<idx_t>(n);
        ret->counts_ = create_host_buffer<i32>(n_blocks, n);
        ret->total_  = create_host_buffer<i32>(n);
        for (ptrdiff_t i = 0; i < n_mesh_nodes; ++i) {
            if (position->data()[i]) {
                ret->nodes_->data()[position->data()[i] - 1] = static_cast<idx_t>(i);
            }
        }
        for (size_t b = 0; b < n_blocks; ++b) {
            const auto block = mesh->block(b);
            for (int d = 0; d < block->n_nodes_per_element(); ++d) {
                const idx_t *const row = block->elements()->data()[d];
                for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                    if (const idx_t at = position->data()[row[e]]) {
                        ret->counts_->data()[b][at - 1]++;
                        ret->total_->data()[at - 1]++;
                    }
                }
            }
        }
        return ret;
    }

}  // namespace smesh
