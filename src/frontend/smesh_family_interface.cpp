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

        // f(node) for the nodes of every element of a block, by all the threads
        const auto each_node = [&](const size_t b, const auto &f) {
            const auto      block = mesh->block(b);
            const int       nxe   = block->n_nodes_per_element();
            const ptrdiff_t n     = block->n_elements();
#pragma omp parallel for collapse(2)
            for (int d = 0; d < nxe; ++d) {
                for (ptrdiff_t e = 0; e < n; ++e) f(block->elements()->data()[d][e]);
            }
        };

        // The first family at each node, and whether there is another. One block after the other: at a time the threads
        // write one family.
        const ptrdiff_t n_mesh_nodes = mesh->n_nodes();
        auto            first        = create_host_buffer<int>(n_mesh_nodes);
        auto            position     = create_host_buffer<idx_t>(n_mesh_nodes);
        for (size_t b = 0; b < n_blocks; ++b) {
            const int id = static_cast<int>(family(b)) + 1;
            each_node(b, [first = first->data(), position = position->data(), id](const idx_t node) {
                int seen;
#pragma omp atomic read
                seen = first[node];
                if (seen == 0) {
#pragma omp atomic write
                    first[node] = id;
                } else if (seen != id) {
#pragma omp atomic write
                    position[node] = 1;
                }
            });
        }
        idx_t n = 0;
        for (ptrdiff_t i = 0; i < n_mesh_nodes; ++i) {
            if (position->data()[i]) position->data()[i] = ++n;
        }

        auto ret     = std::make_shared<FamilyInterface>();
        ret->nodes_  = create_host_buffer<idx_t>(n);
        ret->counts_ = create_host_buffer<i32>(n_blocks, n);
        ret->total_  = create_host_buffer<i32>(n);
#pragma omp parallel for
        for (ptrdiff_t i = 0; i < n_mesh_nodes; ++i) {
            if (position->data()[i]) ret->nodes_->data()[position->data()[i] - 1] = static_cast<idx_t>(i);
        }
        for (size_t b = 0; b < n_blocks; ++b) {
            each_node(b, [position = position->data(), count = ret->counts_->data()[b], total = ret->total_->data()](const idx_t node) {
                if (const idx_t at = position[node]) {
#pragma omp atomic update
                    count[at - 1]++;
#pragma omp atomic update
                    total[at - 1]++;
                }
            });
        }
        return ret;
    }

}  // namespace smesh
