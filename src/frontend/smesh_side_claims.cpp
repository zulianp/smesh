#include "smesh_side_claims.hpp"

#ifdef SMESH_ENABLE_MPI
#include "smesh_alltoallv.impl.hpp"
#include "smesh_decompose.hpp"
#include "smesh_distributed_base.hpp"
#endif

#include <algorithm>
#include <type_traits>

namespace smesh {

static_assert(std::is_standard_layout<SideClaim>::value && sizeof(SideClaim) == 5 * sizeof(large_idx_t),
              "claims are sent as five numbers");

static void smallest_of_each_side(const std::vector<SideClaim> &claims, std::vector<large_idx_t> &smallest) {
    std::vector<ptrdiff_t> order(claims.size());
    for (size_t i = 0; i < order.size(); ++i) {
        order[i] = (ptrdiff_t)i;
    }
    std::sort(order.begin(), order.end(), [&](const ptrdiff_t a, const ptrdiff_t b) {
        const SideClaim &l = claims[(size_t)a], &r = claims[(size_t)b];
        return l.corners != r.corners ? l.corners < r.corners : l.claim < r.claim;
    });
    smallest.resize(claims.size());
    for (size_t i = 0, first = 0; i < order.size(); ++i) {
        if (claims[(size_t)order[i]].corners != claims[(size_t)order[first]].corners) {
            first = i;
        }
        smallest[(size_t)order[i]] = claims[(size_t)order[first]].claim;
    }
}

int smallest_side_claims(const Mesh &mesh, const std::vector<SideClaim> &claims, std::vector<large_idx_t> &smallest) {
#ifdef SMESH_ENABLE_MPI
    if (mesh.is_distributed()) {
        // The rank of the first corner answers.
        const MPI_Comm  comm      = mesh.comm()->get();
        const int       size      = mesh.comm()->size();
        const ptrdiff_t n_space   = std::max<ptrdiff_t>(mesh.distributed()->n_nodes_global(), size);
        constexpr i64   max_chunk = static_cast<i64>(1) << 20;
        const auto      answers   = [&](const SideClaim &c) { return (size_t)rank_owner(n_space, (ptrdiff_t)c.corners[0], size); };

        std::vector<i64> send_count((size_t)size, 0), recv_count((size_t)size, 0);
        std::vector<i64> send_displs((size_t)size + 1, 0), recv_displs((size_t)size + 1, 0);
        for (const SideClaim &c : claims) {
            send_count[answers(c)]++;
        }
        SMESH_MPI_CATCH(MPI_Alltoall(send_count.data(), 1, mpi_type<i64>(), recv_count.data(), 1, mpi_type<i64>(), comm));
        for (size_t r = 0; r < (size_t)size; ++r) {
            send_displs[r + 1] = send_displs[r] + send_count[r];
            recv_displs[r + 1] = recv_displs[r] + recv_count[r];
        }

        std::vector<i64>       next(send_displs.begin(), send_displs.end() - 1);
        std::vector<size_t>    slot(claims.size());
        std::vector<SideClaim> send(claims.size()), here((size_t)recv_displs[(size_t)size]);
        for (size_t i = 0; i < claims.size(); ++i) {
            slot[i]       = (size_t)next[answers(claims[i])]++;
            send[slot[i]] = claims[i];
        }
        if (all_to_allv_64v(reinterpret_cast<const large_idx_t *>(send.data()),
                            send_count.data(),
                            send_displs.data(),
                            reinterpret_cast<large_idx_t *>(here.data()),
                            recv_count.data(),
                            recv_displs.data(),
                            5,
                            comm,
                            max_chunk) != SMESH_SUCCESS) {
            return SMESH_FAILURE;
        }

        std::vector<large_idx_t> answer, reply(claims.size());
        smallest_of_each_side(here, answer);
        if (all_to_allv_64v(answer.data(),
                            recv_count.data(),
                            recv_displs.data(),
                            reply.data(),
                            send_count.data(),
                            send_displs.data(),
                            1,
                            comm,
                            max_chunk) != SMESH_SUCCESS) {
            return SMESH_FAILURE;
        }
        smallest.resize(claims.size());
        for (size_t i = 0; i < claims.size(); ++i) {
            smallest[i] = reply[slot[i]];
        }
        return SMESH_SUCCESS;
    }
#endif
    smallest_of_each_side(claims, smallest);
    return SMESH_SUCCESS;
}

}  // namespace smesh
