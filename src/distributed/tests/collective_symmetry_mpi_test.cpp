// Collective operations on ranks that hold nothing, or something different from their peers: every
// rank takes the same path through the collectives (a hang is a failure: ctest's TIMEOUT), and the
// results are the serial ones.
//
// - fewer elements than ranks through the reordered read, then refine, promote and
//   to_semistructured with empty partitions;
// - skin_sideset on a multi-block mesh where ranks have no skin on a block;
// - WEDGE6 and PYRAMID5 skins where ranks see only triangles or only quadrilaterals;
// - create_nodeset_from_sideset with empty ranks;
// - Mesh::write into a missing parent folder (succeeds everywhere) and under a file (fails
//   everywhere).

#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "smesh_alloc.hpp"
#include "smesh_distributed_read.hpp"
#include "smesh_distributed_reorder.hpp"
#include "smesh_mesh.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_sideset.hpp"
#include "smesh_test.hpp"

using namespace smesh;

namespace {

Path shared_tmp_path(const char *prefix) {
    auto comm  = Communicator::world();
    int  token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr));
    }
    comm->broadcast(&token, 1, 0);
    char buf[256];
    std::snprintf(buf, sizeof(buf), "/tmp/%s_%d_%d", prefix, comm->size(), token);
    return Path(buf);
}

// The serial mesh written by rank 0, read by every rank.
std::shared_ptr<Mesh> distribute(const std::shared_ptr<Mesh> &serial, const Path &path) {
    auto comm = Communicator::world();
    int  ok   = 1;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        ok = serial->write(path) == SMESH_SUCCESS;
    }
    comm->broadcast(&ok, 1, 0);
    if (!ok) {
        return nullptr;
    }
    return Mesh::create_from_file(comm, path);
}

void remove_on_rank0(const Path &path) {
    auto comm = Communicator::world();
    comm->barrier();
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
}

i64 global_sum(const i64 v) { return Communicator::world()->sum(v); }

// Same value on every rank.
int uniform(const i64 v) {
    auto      comm = Communicator::world();
    const i64 hi   = comm->max(v);
    const i64 lo   = -comm->max(-v);
    return hi == lo;
}

std::shared_ptr<Mesh> wedge_column(const ptrdiff_t layers) {
    // One prism of two triangles, many layers high: the ranks in the middle hold only side faces
    // (quadrilaterals) of the skin, the ranks at the ends the triangles too.
    auto q2  = Mesh::create_tri3_square(Communicator::self(), 1, 1);
    auto p3  = create_host_buffer<geom_t>(3, static_cast<size_t>(q2->n_nodes()));
    const size_t nb = static_cast<size_t>(q2->n_nodes()) * sizeof(geom_t);
    std::memcpy(p3->data()[0], q2->points()->data()[0], nb);
    std::memcpy(p3->data()[1], q2->points()->data()[1], nb);
    std::memset(p3->data()[2], 0, nb);
    auto tri = std::make_shared<Mesh>(Communicator::self(), q2->blocks(), p3);
    return extrude(tri, static_cast<geom_t>(layers), static_cast<int>(layers));
}

// A strip of pyramid pairs along x, each pair glued at its base: the skin is triangles only.
std::shared_ptr<Mesh> pyramid_strip(const ptrdiff_t pairs) {
    const ptrdiff_t n_line  = pairs + 1;
    const ptrdiff_t n_nodes = 2 * n_line + 2 * pairs;
    auto            points  = create_host_buffer<geom_t>(3, static_cast<size_t>(n_nodes));
    auto            elems   = create_host_buffer<idx_t>(5, static_cast<size_t>(2 * pairs));
    geom_t *const   x = points->data()[0], *const y = points->data()[1], *const z = points->data()[2];
    for (ptrdiff_t i = 0; i < n_line; ++i) {
        x[i] = static_cast<geom_t>(i), y[i] = 0, z[i] = 0;
        x[n_line + i] = static_cast<geom_t>(i), y[n_line + i] = 1, z[n_line + i] = 0;
    }
    const ptrdiff_t apex0 = 2 * n_line;
    for (ptrdiff_t p = 0; p < pairs; ++p) {
        x[apex0 + p] = static_cast<geom_t>(p) + geom_t(0.5), y[apex0 + p] = geom_t(0.5), z[apex0 + p] = 1;
        x[apex0 + pairs + p] = static_cast<geom_t>(p) + geom_t(0.5), y[apex0 + pairs + p] = geom_t(0.5),
                          z[apex0 + pairs + p] = -1;
    }
    for (ptrdiff_t p = 0; p < pairs; ++p) {
        const idx_t n00 = static_cast<idx_t>(p), n10 = static_cast<idx_t>(p + 1);
        const idx_t n01 = static_cast<idx_t>(n_line + p), n11 = static_cast<idx_t>(n_line + p + 1);
        const idx_t ap = static_cast<idx_t>(apex0 + p), am = static_cast<idx_t>(apex0 + pairs + p);
        const idx_t p0[5] = {n00, n10, n11, n01, ap};
        const idx_t p1[5] = {n00, n01, n11, n10, am};
        for (int d = 0; d < 5; ++d) {
            elems->data()[d][2 * p]     = p0[d];
            elems->data()[d][2 * p + 1] = p1[d];
        }
    }
    return std::make_shared<Mesh>(Communicator::self(), PYRAMID5, elems, points);
}

// The global size of each part of skin_sidesets, checked to be the serial one.
int check_skin_parts(const std::shared_ptr<Mesh> &serial, const std::shared_ptr<Mesh> &mesh) {
    auto serial_parts = skin_sidesets(serial);
    auto parts        = skin_sidesets(mesh);
    SMESH_TEST_ASSERT(uniform(static_cast<i64>(parts.size())));
    SMESH_TEST_EQ(parts.size(), serial_parts.size());
    for (size_t k = 0; k < parts.size(); ++k) {
        SMESH_TEST_ASSERT(parts[k] != nullptr);
        SMESH_TEST_EQ(global_sum(parts[k]->size()), static_cast<i64>(serial_parts[k]->size()));
    }
    return SMESH_TEST_SUCCESS;
}

}  // namespace

// F1, F2: fewer elements than ranks. The reordered read leaves ranks without elements; refine,
// promote and to_semistructured then run with ranks that have no ghosts or aura.
static int test_fewer_elements_than_ranks() {
    if (Communicator::world()->size() < 2) {
        return SMESH_TEST_SUCCESS;  // the cases need ranks to differ
    }
    auto comm = Communicator::world();
    for (const ptrdiff_t nx : {ptrdiff_t(1), ptrdiff_t(2)}) {
        const Path path   = shared_tmp_path(nx == 1 ? "smesh_cs_one" : "smesh_cs_two");
        auto       serial = Mesh::create_hex8_cube(Communicator::self(), nx, 1, 1);
        auto       mesh   = distribute(serial, path);
        SMESH_TEST_ASSERT(mesh != nullptr);
        SMESH_TEST_EQ(global_sum(mesh->block(0)->n_elements_owned()), static_cast<i64>(nx));
        if (comm->size() > nx) {
            // Some rank has nothing: the case under test.
            SMESH_TEST_ASSERT(-comm->max(-static_cast<i64>(mesh->block(0)->n_elements_owned())) == 0);
        }

        auto refined = refine(mesh, 1);
        auto refined_serial = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        SMESH_TEST_EQ(static_cast<i64>(refined->distributed()->n_elements_global()),
                      static_cast<i64>(refined_serial->n_elements()));
        SMESH_TEST_EQ(static_cast<i64>(refined->distributed()->n_nodes_global()),
                      static_cast<i64>(refined_serial->n_nodes()));

        auto promoted = promote_to(HEX27, mesh);
        auto promoted_serial = promote_to(HEX27, serial);
        SMESH_TEST_ASSERT(promoted != nullptr);
        SMESH_TEST_EQ(static_cast<i64>(promoted->distributed()->n_nodes_global()),
                      static_cast<i64>(promoted_serial->n_nodes()));

        auto ss = to_semistructured(2, mesh);
        auto ss_serial = to_semistructured(2, serial);
        SMESH_TEST_ASSERT(ss != nullptr);
        SMESH_TEST_EQ(static_cast<i64>(ss->distributed()->n_nodes_global()),
                      static_cast<i64>(ss_serial->n_nodes()));
        remove_on_rank0(path);
    }
    return SMESH_TEST_SUCCESS;
}

// distributed_reorder_elements with fewer elements than ranks, called as parallel_sfc_test does:
// a rank without elements passes std::vector<large_idx_t>(0).data(), a null pointer. Every rank
// returns the file order.
static int test_reorder_empty_rank_null_output() {
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;  // the cases need ranks to differ
    }
    const Path path = shared_tmp_path("smesh_cs_reorder");
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        SMESH_TEST_ASSERT(Mesh::create_hex8_cube(Communicator::self(), 1, 1, 1)->write(path) == SMESH_SUCCESS);
    }
    comm->barrier();
    int       nxe = 0, sdim = 0;
    ptrdiff_t n_local = 0, n_global = 0, n_local_nodes = 0, n_global_nodes = 0;
    idx_t   **elements = nullptr;
    geom_t  **points   = nullptr;
    SMESH_TEST_ASSERT(mesh_block_from_folder<idx_t>(comm->get(), path, &nxe, &elements, &n_local, &n_global) ==
                      SMESH_SUCCESS);
    SMESH_TEST_ASSERT(mesh_coordinates_from_folder<geom_t>(comm->get(), path, &sdim, &points, &n_local_nodes,
                                                           &n_global_nodes) == SMESH_SUCCESS);
    SMESH_TEST_EQ(static_cast<i64>(n_global), static_cast<i64>(1));
    std::vector<large_idx_t> sorted_ids(static_cast<size_t>(n_local));
    SMESH_TEST_ASSERT(-comm->max(-static_cast<i64>(n_local)) == 0);  // some rank passes null
    const int status = distributed_reorder_elements<idx_t, geom_t>(
            comm->get(), nxe, n_local, n_global, elements, n_global_nodes, points, sorted_ids.data());
    SMESH_TEST_EQ(status, SMESH_SUCCESS);
    for (ptrdiff_t e = 0; e < n_local; ++e) {
        SMESH_TEST_EQ(static_cast<i64>(sorted_ids[static_cast<size_t>(e)]), static_cast<i64>(0));
    }
    for (int d = 0; d < nxe; ++d) SMESH_FREE(elements[d]);
    SMESH_FREE(elements);
    for (int d = 0; d < sdim; ++d) SMESH_FREE(points[d]);
    SMESH_FREE(points);
    remove_on_rank0(path);
    return SMESH_TEST_SUCCESS;
}

// F3: two blocks, the second without elements: skin_sideset returns the first block's skin on
// every rank, including ranks without any skin of it.
static int test_skin_sideset_multiblock() {
    if (Communicator::world()->size() < 2) {
        return SMESH_TEST_SUCCESS;  // the cases need ranks to differ
    }
    auto            comm  = Communicator::world();
    const ptrdiff_t nx    = 2 * comm->size() + 2;
    auto            cube  = Mesh::create_hex8_cube(Communicator::self(), nx, 3, 3);
    std::vector<std::shared_ptr<Mesh::Block>> blocks;
    blocks.push_back(std::make_shared<Mesh::Block>("hex", HEX8, cube->elements(0)));
    blocks.push_back(std::make_shared<Mesh::Block>("none", HEX8, create_host_buffer<idx_t>(8, 0)));
    auto serial = std::make_shared<Mesh>(Communicator::self(), blocks, cube->points());

    const Path path = shared_tmp_path("smesh_cs_skin_mb");
    auto       mesh = distribute(serial, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_EQ(static_cast<int>(mesh->n_blocks()), 2);

    auto skin = skin_sideset(mesh);
    SMESH_TEST_ASSERT(skin != nullptr);
    SMESH_TEST_EQ(global_sum(skin->size()), static_cast<i64>(skin_sideset(cube)->size()));
    SMESH_TEST_EQ(check_skin_parts(serial, mesh), SMESH_TEST_SUCCESS);
    remove_on_rank0(path);
    return SMESH_TEST_SUCCESS;
}

// F4: mixed-arity skins split into a triangle part and a quadrilateral part on every rank, also
// on ranks holding only one kind.
static int test_mixed_arity_skins() {
    if (Communicator::world()->size() < 2) {
        return SMESH_TEST_SUCCESS;  // the cases need ranks to differ
    }
    auto comm = Communicator::world();
    {
        auto       serial = wedge_column(4 * comm->size());
        const Path path   = shared_tmp_path("smesh_cs_wedge");
        auto       mesh   = distribute(serial, path);
        SMESH_TEST_ASSERT(mesh != nullptr);
        SMESH_TEST_EQ(mesh->element_type(0), WEDGE6);
        SMESH_TEST_EQ(check_skin_parts(serial, mesh), SMESH_TEST_SUCCESS);
        remove_on_rank0(path);
    }
    {
        auto       serial = pyramid_strip(2 * comm->size());
        const Path path   = shared_tmp_path("smesh_cs_pyramid");
        auto       mesh   = distribute(serial, path);
        SMESH_TEST_ASSERT(mesh != nullptr);
        SMESH_TEST_EQ(mesh->element_type(0), PYRAMID5);
        SMESH_TEST_EQ(check_skin_parts(serial, mesh), SMESH_TEST_SUCCESS);
        remove_on_rank0(path);
    }
    return SMESH_TEST_SUCCESS;
}

// F5: the nodes of a sideset, with ranks holding neither sides nor nodes.
static int test_nodeset_from_sideset_empty_rank() {
    if (Communicator::world()->size() < 2) {
        return SMESH_TEST_SUCCESS;  // the cases need ranks to differ
    }
    const Path path   = shared_tmp_path("smesh_cs_nodeset");
    auto       serial = Mesh::create_hex8_cube(Communicator::self(), 1, 1, 1);
    auto       mesh   = distribute(serial, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    auto ss = Sideset::create_from_plane(mesh, 1, 0, 0, 0.0);
    SMESH_TEST_ASSERT(uniform(static_cast<i64>(ss.size())));
    SMESH_TEST_ASSERT(!ss.empty());
    auto ns = create_nodeset_from_sideset(mesh, ss[0]);
    SMESH_TEST_ASSERT(ns != nullptr);
    // Each node of the face once, counted where it is owned.
    const ptrdiff_t n_owned = mesh->distributed()->n_nodes_owned();
    i64             owned   = 0;
    for (size_t i = 0; i < ns->size(); ++i) {
        owned += ns->data()[i] < n_owned;
    }
    SMESH_TEST_EQ(global_sum(owned), static_cast<i64>(4));
    remove_on_rank0(path);
    return SMESH_TEST_SUCCESS;
}

// F6: Mesh::write makes missing parent folders, and fails on every rank where it cannot.
static int test_write_missing_parent() {
    if (Communicator::world()->size() < 2) {
        return SMESH_TEST_SUCCESS;  // the cases need ranks to differ
    }
    auto       comm = Communicator::world();
    const Path base = shared_tmp_path("smesh_cs_write");
    if (comm->rank() == 0) {
        std::filesystem::remove_all(base.to_string());
        std::filesystem::create_directories(base.to_string());
        std::ofstream(( base / "file").c_str()) << "not a folder\n";
    }
    comm->barrier();

    const ptrdiff_t nx = 2 * comm->size();
    auto single = distribute(Mesh::create_hex8_cube(Communicator::self(), nx, 2, 2), base / "in_single");
    auto multi  = distribute(Mesh::create_hex8_checkerboard_cube(Communicator::self(), nx, 2, 2), base / "in_multi");
    SMESH_TEST_ASSERT(single != nullptr && multi != nullptr);
    SMESH_TEST_ASSERT(multi->n_blocks() > 1);

    for (const auto &mesh : {single, multi}) {
        const std::string name = mesh->n_blocks() > 1 ? "multi" : "single";
        const Path        made = base / "missing" / name / "mesh";
        SMESH_TEST_EQ(mesh->write(made), SMESH_SUCCESS);
        int has_meta = 0;
        if (comm->rank() == 0) {
            has_meta = std::filesystem::exists((made / "meta.yaml").to_string());
        }
        comm->broadcast(&has_meta, 1, 0);
        SMESH_TEST_ASSERT(has_meta);
        auto back = Mesh::create_from_file(comm, made);
        SMESH_TEST_ASSERT(back != nullptr);
        SMESH_TEST_EQ(static_cast<i64>(back->distributed()->n_nodes_global()),
                      static_cast<i64>(mesh->distributed()->n_nodes_global()));

        // Under a file: no folder can be made; every rank returns the failure.
        SMESH_TEST_EQ(mesh->write(base / "file" / name), SMESH_FAILURE);
    }
    remove_on_rank0(base);
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char **argv) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_fewer_elements_than_ranks);
    SMESH_RUN_TEST(test_reorder_empty_rank_null_output);
    SMESH_RUN_TEST(test_skin_sideset_multiblock);
    SMESH_RUN_TEST(test_mixed_arity_skins);
    SMESH_RUN_TEST(test_nodeset_from_sideset_empty_rank);
    SMESH_RUN_TEST(test_write_missing_parent);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
