#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "smesh_adjacency.hpp"
#include "smesh_cut_quad.hpp"
#include "smesh_edgeset.hpp"
#include "smesh_mesh.hpp"
#include "smesh_nodeset.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_sideset.hpp"
#include "smesh_test.hpp"

#ifdef SMESH_ENABLE_MPI
#include "smesh_distributed_base.hpp"
#endif

using namespace smesh;

[[maybe_unused]] static Path make_tmp_path(const char *prefix, const int token) {
    auto comm = Communicator::world();
    char buf[256];
    std::snprintf(buf, sizeof(buf), "/tmp/%s_%d_%d", prefix, comm->size(), token);
    return Path(buf);
}

[[maybe_unused]] static std::shared_ptr<Mesh> create_tri3_square_3d(const ptrdiff_t nx, const ptrdiff_t ny) {
    auto t2 = Mesh::create_tri3_square(Communicator::self(), nx, ny);
    auto p3 = create_host_buffer<geom_t>(3, static_cast<size_t>(t2->n_nodes()));
    std::memcpy(p3->data()[0], t2->points()->data()[0], static_cast<size_t>(t2->n_nodes()) * sizeof(geom_t));
    std::memcpy(p3->data()[1], t2->points()->data()[1], static_cast<size_t>(t2->n_nodes()) * sizeof(geom_t));
    std::memset(p3->data()[2], 0, static_cast<size_t>(t2->n_nodes()) * sizeof(geom_t));
    return std::make_shared<Mesh>(Communicator::self(), t2->blocks(), p3);
}

[[maybe_unused]] static std::shared_ptr<Mesh> create_quad4_square_3d(const ptrdiff_t nx, const ptrdiff_t ny) {
    auto q2 = Mesh::create_quad4_square(Communicator::self(), nx, ny);
    auto p3 = create_host_buffer<geom_t>(3, static_cast<size_t>(q2->n_nodes()));
    std::memcpy(p3->data()[0], q2->points()->data()[0], static_cast<size_t>(q2->n_nodes()) * sizeof(geom_t));
    std::memcpy(p3->data()[1], q2->points()->data()[1], static_cast<size_t>(q2->n_nodes()) * sizeof(geom_t));
    std::memset(p3->data()[2], 0, static_cast<size_t>(q2->n_nodes()) * sizeof(geom_t));
    return std::make_shared<Mesh>(Communicator::self(), q2->blocks(), p3);
}

[[maybe_unused]] static std::shared_ptr<Mesh> create_edge2_line_3d(const ptrdiff_t n_seg, const enum ElemType et = EDGE2) {
    auto elems = create_host_buffer<idx_t>(2, static_cast<size_t>(n_seg));
    auto pts   = create_host_buffer<geom_t>(3, static_cast<size_t>(n_seg + 1));
    for (ptrdiff_t i = 0; i < n_seg; ++i) {
        elems->data()[0][i] = static_cast<idx_t>(i);
        elems->data()[1][i] = static_cast<idx_t>(i + 1);
    }
    for (ptrdiff_t i = 0; i <= n_seg; ++i) {
        pts->data()[0][i] = static_cast<geom_t>(i);
        pts->data()[1][i] = 0;
        pts->data()[2][i] = 0;
    }
    return std::make_shared<Mesh>(Communicator::self(), et, elems, pts);
}

[[maybe_unused]] static int check_owned_gids_unique(const Mesh &mesh) {
#ifndef SMESH_ENABLE_MPI
    SMESH_UNUSED(mesh);
    return SMESH_TEST_SUCCESS;
#else
    SMESH_TEST_ASSERT(mesh.is_distributed());
    auto               dist    = mesh.distributed();
    const ptrdiff_t    n_owned = dist->n_nodes_owned();
    const large_idx_t *map     = dist->node_mapping()->data();
    std::vector<large_idx_t> local(static_cast<size_t>(n_owned));
    for (ptrdiff_t i = 0; i < n_owned; ++i) {
        local[static_cast<size_t>(i)] = map[i];
    }
    std::sort(local.begin(), local.end());
    SMESH_TEST_ASSERT(std::unique(local.begin(), local.end()) == local.end());

    ptrdiff_t n_owned_sum = 0;
    SMESH_MPI_CATCH(MPI_Allreduce(&n_owned, &n_owned_sum, 1, mpi_type<ptrdiff_t>(), MPI_SUM, mesh.comm()->get()));
    SMESH_TEST_EQ(n_owned_sum, dist->n_nodes_global());
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_hex8_refine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr));
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_hex_refine", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    const ptrdiff_t ny = 2;
    const ptrdiff_t nz = 2;
    ptrdiff_t       serial_nnodes    = 0;
    ptrdiff_t       serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = Mesh::create_hex8_cube(Communicator::self(), nx, ny, nz);
        SMESH_TEST_ASSERT(serial != nullptr);
        auto refined = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        serial_nnodes    = refined->n_nodes();
        serial_nelements = refined->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());

    auto refined = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_ASSERT(refined->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), static_cast<int>(mesh->n_blocks()));
    SMESH_TEST_EQ(refined->element_type(0), HEX8);
    SMESH_TEST_EQ(refined->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(refined->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(refined->block(0)->n_elements(), mesh->block(0)->n_elements() * 8);
    SMESH_TEST_EQ(refined->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned() * 8);
    SMESH_TEST_EQ(check_owned_gids_unique(*refined), SMESH_TEST_SUCCESS);
    SMESH_TEST_ASSERT(refined->sidesets().empty());

    auto coarse_ss = Sideset::create_from_plane(mesh, 1, 0, 0, 0.0);
    SMESH_TEST_ASSERT(!coarse_ss.empty());
    mesh->add_sideset("left", coarse_ss[0]);
    auto ns_buf = create_nodeset_from_sideset(mesh, coarse_ss[0]);
    SMESH_TEST_ASSERT(ns_buf != nullptr);
    mesh->add_nodeset("left_nodes", Nodeset::create(mesh->comm(), ns_buf));
    auto refined_reg = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined_reg != nullptr);
    SMESH_TEST_EQ(refined_reg->sidesets("left").size(), static_cast<size_t>(1));
    SMESH_TEST_EQ(refined_reg->sidesets("left")[0]->size(), coarse_ss[0]->size() * 4);
    SMESH_TEST_EQ(refined_reg->nodesets("left_nodes").size(), static_cast<size_t>(1));
    SMESH_TEST_ASSERT(refined_reg->nodesets("left_nodes")[0]->size() >=
                      static_cast<ptrdiff_t>(ns_buf->size()));
    auto mapped = map_sideset_through_refine(mesh, coarse_ss[0], refined_reg);
    SMESH_TEST_ASSERT(mapped != nullptr);
    SMESH_TEST_EQ(mapped->size(), refined_reg->sidesets("left")[0]->size());
    SMESH_TEST_EQ(mapped->block_id(), coarse_ss[0]->block_id());
    for (ptrdiff_t i = 0; i < mapped->size(); ++i) {
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] >= 0);
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] < refined_reg->n_elements(mapped->block_id()));
    }

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_serial_trishell3_refine() {
    auto tri = Mesh::create_tri3_square(Communicator::self(), 2, 2);
    SMESH_TEST_ASSERT(tri != nullptr);
    const ptrdiff_t n_e = tri->n_elements();
    tri->set_element_type(0, TRISHELL3);
    SMESH_TEST_EQ(tri->element_type(0), TRISHELL3);
    auto refined = refine(tri, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_EQ(refined->element_type(0), TRISHELL3);
    SMESH_TEST_EQ(refined->n_elements(), n_e * 4);
    return SMESH_TEST_SUCCESS;
}

static int test_mpi_tet4_refine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 10;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_tet_refine", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    const ptrdiff_t ny = 2;
    const ptrdiff_t nz = 2;
    ptrdiff_t       serial_nnodes    = 0;
    ptrdiff_t       serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = Mesh::create_tet4_cube(Communicator::self(), nx, ny, nz);
        SMESH_TEST_ASSERT(serial != nullptr);
        auto refined = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        serial_nnodes    = refined->n_nodes();
        serial_nelements = refined->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());

    auto refined = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_ASSERT(refined->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), static_cast<int>(mesh->n_blocks()));
    SMESH_TEST_EQ(refined->element_type(0), TET4);
    SMESH_TEST_EQ(refined->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(refined->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(refined->block(0)->n_elements(), mesh->block(0)->n_elements() * 8);
    SMESH_TEST_EQ(refined->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned() * 8);
    SMESH_TEST_EQ(check_owned_gids_unique(*refined), SMESH_TEST_SUCCESS);

    auto coarse_ss = Sideset::create_from_plane(mesh, 1, 0, 0, 0.0);
    SMESH_TEST_ASSERT(!coarse_ss.empty());
    auto mapped = map_sideset_through_refine(mesh, coarse_ss[0], refined);
    SMESH_TEST_ASSERT(mapped != nullptr);
    SMESH_TEST_EQ(mapped->size(), coarse_ss[0]->size() * 4);
    SMESH_TEST_EQ(mapped->block_id(), coarse_ss[0]->block_id());
    for (ptrdiff_t i = 0; i < mapped->size(); ++i) {
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] >= 0);
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] < refined->n_elements(mapped->block_id()));
    }

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_tri3_refine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 11;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_tri_refine", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    const ptrdiff_t ny = 2;
    ptrdiff_t       serial_nnodes    = 0;
    ptrdiff_t       serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = create_tri3_square_3d(nx, ny);
        SMESH_TEST_ASSERT(serial != nullptr);
        auto refined = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        serial_nnodes    = refined->n_nodes();
        serial_nelements = refined->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());

    auto refined = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_ASSERT(refined->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), static_cast<int>(mesh->n_blocks()));
    SMESH_TEST_EQ(refined->element_type(0), TRI3);
    SMESH_TEST_EQ(refined->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(refined->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(refined->block(0)->n_elements(), mesh->block(0)->n_elements() * 4);
    SMESH_TEST_EQ(refined->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned() * 4);
    SMESH_TEST_EQ(check_owned_gids_unique(*refined), SMESH_TEST_SUCCESS);

    auto coarse_ss = Sideset::create_from_selector(
            mesh, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
    SMESH_TEST_ASSERT(!coarse_ss.empty());
    auto mapped = map_sideset_through_refine(mesh, coarse_ss[0], refined);
    SMESH_TEST_ASSERT(mapped != nullptr);
    SMESH_TEST_EQ(mapped->size(), coarse_ss[0]->size() * 2);
    SMESH_TEST_EQ(mapped->block_id(), coarse_ss[0]->block_id());
    for (ptrdiff_t i = 0; i < mapped->size(); ++i) {
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] >= 0);
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] < refined->n_elements(mapped->block_id()));
    }

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_trishell3_refine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 14;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_trishell_refine", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    const ptrdiff_t ny = 2;
    ptrdiff_t       serial_nnodes    = 0;
    ptrdiff_t       serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = create_tri3_square_3d(nx, ny);
        SMESH_TEST_ASSERT(serial != nullptr);
        serial->set_element_type(0, TRISHELL3);
        auto refined = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        SMESH_TEST_EQ(refined->element_type(0), TRISHELL3);
        serial_nnodes    = refined->n_nodes();
        serial_nelements = refined->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());
    SMESH_TEST_EQ(mesh->element_type(0), TRISHELL3);

    auto refined = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_ASSERT(refined->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), static_cast<int>(mesh->n_blocks()));
    SMESH_TEST_EQ(refined->element_type(0), TRISHELL3);
    SMESH_TEST_EQ(refined->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(refined->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(refined->block(0)->n_elements(), mesh->block(0)->n_elements() * 4);
    SMESH_TEST_EQ(refined->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned() * 4);
    SMESH_TEST_EQ(check_owned_gids_unique(*refined), SMESH_TEST_SUCCESS);

    auto coarse_ss = Sideset::create_from_selector(
            mesh, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
    SMESH_TEST_ASSERT(!coarse_ss.empty());
    auto mapped = map_sideset_through_refine(mesh, coarse_ss[0], refined);
    SMESH_TEST_ASSERT(mapped != nullptr);
    SMESH_TEST_EQ(mapped->size(), coarse_ss[0]->size() * 2);
    SMESH_TEST_EQ(mapped->block_id(), coarse_ss[0]->block_id());
    for (ptrdiff_t i = 0; i < mapped->size(); ++i) {
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] >= 0);
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] < refined->n_elements(mapped->block_id()));
    }

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_edge2_refine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 15;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_edge_refine", token);

    const ptrdiff_t n_seg            = std::max<ptrdiff_t>(4 * comm->size(), 8);
    ptrdiff_t       serial_nnodes    = 0;
    ptrdiff_t       serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = create_edge2_line_3d(n_seg);
        SMESH_TEST_ASSERT(serial != nullptr);
        auto refined = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        serial_nnodes    = refined->n_nodes();
        serial_nelements = refined->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());

    auto refined = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_ASSERT(refined->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), static_cast<int>(mesh->n_blocks()));
    SMESH_TEST_EQ(refined->element_type(0), EDGE2);
    SMESH_TEST_EQ(refined->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(refined->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(refined->block(0)->n_elements(), mesh->block(0)->n_elements() * 2);
    SMESH_TEST_EQ(refined->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned() * 2);
    SMESH_TEST_EQ(check_owned_gids_unique(*refined), SMESH_TEST_SUCCESS);

    auto coarse_ss = Sideset::create_from_selector(
            mesh, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
    SMESH_TEST_ASSERT(!coarse_ss.empty());
    auto mapped = map_sideset_through_refine(mesh, coarse_ss[0], refined);
    SMESH_TEST_ASSERT(mapped != nullptr);
    SMESH_TEST_EQ(mapped->size(), coarse_ss[0]->size());
    SMESH_TEST_EQ(mapped->block_id(), coarse_ss[0]->block_id());
    for (ptrdiff_t i = 0; i < mapped->size(); ++i) {
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] >= 0);
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] < refined->n_elements(mapped->block_id()));
        SMESH_TEST_EQ(mapped->lfi()->data()[i], coarse_ss[0]->lfi()->data()[i]);
    }

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_quad4_refine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 12;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_quad_refine", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    const ptrdiff_t ny = 2;
    ptrdiff_t       serial_nnodes    = 0;
    ptrdiff_t       serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = create_quad4_square_3d(nx, ny);
        SMESH_TEST_ASSERT(serial != nullptr);
        auto refined = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        serial_nnodes    = refined->n_nodes();
        serial_nelements = refined->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());

    auto refined = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_ASSERT(refined->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), static_cast<int>(mesh->n_blocks()));
    SMESH_TEST_EQ(refined->element_type(0), QUAD4);
    SMESH_TEST_EQ(refined->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(refined->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(refined->block(0)->n_elements(), mesh->block(0)->n_elements() * 4);
    SMESH_TEST_EQ(refined->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned() * 4);
    SMESH_TEST_EQ(check_owned_gids_unique(*refined), SMESH_TEST_SUCCESS);

    auto coarse_ss = Sideset::create_from_selector(
            mesh, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
    SMESH_TEST_ASSERT(!coarse_ss.empty());
    auto mapped = map_sideset_through_refine(mesh, coarse_ss[0], refined);
    SMESH_TEST_ASSERT(mapped != nullptr);
    SMESH_TEST_EQ(mapped->size(), coarse_ss[0]->size() * 2);
    SMESH_TEST_EQ(mapped->block_id(), coarse_ss[0]->block_id());
    for (ptrdiff_t i = 0; i < mapped->size(); ++i) {
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] >= 0);
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] < refined->n_elements(mapped->block_id()));
    }

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_wedge6_refine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 13;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_wedge_refine", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    const ptrdiff_t ny = 2;
    ptrdiff_t       serial_nnodes    = 0;
    ptrdiff_t       serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = extrude(create_tri3_square_3d(nx, ny), 1.0, 1);
        SMESH_TEST_ASSERT(serial != nullptr);
        SMESH_TEST_EQ(serial->element_type(0), WEDGE6);
        auto refined = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        serial_nnodes    = refined->n_nodes();
        serial_nelements = refined->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());

    auto refined = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_ASSERT(refined->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), static_cast<int>(mesh->n_blocks()));
    SMESH_TEST_EQ(refined->element_type(0), WEDGE6);
    SMESH_TEST_EQ(refined->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(refined->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(refined->block(0)->n_elements(), mesh->block(0)->n_elements() * 8);
    SMESH_TEST_EQ(refined->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned() * 8);
    SMESH_TEST_EQ(check_owned_gids_unique(*refined), SMESH_TEST_SUCCESS);

    auto coarse_ss = Sideset::create_from_selector(
            mesh, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
    SMESH_TEST_ASSERT(!coarse_ss.empty());
    auto mapped = map_sideset_through_refine(mesh, coarse_ss[0], refined);
    SMESH_TEST_ASSERT(mapped != nullptr);
    SMESH_TEST_EQ(mapped->size(), coarse_ss[0]->size() * 4);
    SMESH_TEST_EQ(mapped->block_id(), coarse_ss[0]->block_id());
    const enum ElemType parent_side = side_type(WEDGE6, coarse_ss[0]->lfi()->data()[0]);
    for (ptrdiff_t i = 0; i < mapped->size(); ++i) {
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] >= 0);
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] < refined->n_elements(mapped->block_id()));
        SMESH_TEST_EQ(side_type(WEDGE6, mapped->lfi()->data()[i]), parent_side);
    }

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_hex_wedge_refine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 19;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_hex_wedge_refine", token);

    ptrdiff_t serial_nnodes    = 0;
    ptrdiff_t serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = Mesh::create_hex_dominant_cylinder(Communicator::self(), 1, 1, 1, 8, 2, 0);
        SMESH_TEST_ASSERT(serial != nullptr);
        SMESH_TEST_EQ(static_cast<int>(serial->n_blocks()), 2);
        SMESH_TEST_EQ(serial->element_type(0), HEX8);
        SMESH_TEST_EQ(serial->element_type(1), WEDGE6);
        auto refined = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        serial_nnodes    = refined->n_nodes();
        serial_nelements = refined->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(mesh->n_blocks()), 2);
    SMESH_TEST_EQ(mesh->element_type(0), HEX8);
    SMESH_TEST_EQ(mesh->element_type(1), WEDGE6);

    auto refined = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_ASSERT(refined->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), 2);
    SMESH_TEST_EQ(refined->element_type(0), HEX8);
    SMESH_TEST_EQ(refined->element_type(1), WEDGE6);
    SMESH_TEST_EQ(refined->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(refined->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(refined->block(0)->n_elements(), mesh->block(0)->n_elements() * 8);
    SMESH_TEST_EQ(refined->block(1)->n_elements(), mesh->block(1)->n_elements() * 8);
    SMESH_TEST_EQ(refined->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned() * 8);
    SMESH_TEST_EQ(refined->block(1)->n_elements_owned(), mesh->block(1)->n_elements_owned() * 8);
    SMESH_TEST_EQ(check_owned_gids_unique(*refined), SMESH_TEST_SUCCESS);

    auto coarse_ss = Sideset::create_from_selector(
            mesh, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
    SMESH_TEST_ASSERT(!coarse_ss.empty());
    auto mapped = map_sideset_through_refine(mesh, coarse_ss[0], refined);
    SMESH_TEST_ASSERT(mapped != nullptr);
    SMESH_TEST_EQ(mapped->size(), coarse_ss[0]->size() * 4);
    SMESH_TEST_EQ(mapped->block_id(), coarse_ss[0]->block_id());
    for (ptrdiff_t i = 0; i < mapped->size(); ++i) {
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] >= 0);
        SMESH_TEST_ASSERT(mapped->parent()->data()[i] < refined->n_elements(mapped->block_id()));
    }

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

[[maybe_unused]] static std::shared_ptr<Mesh> create_pyramid_pairs_serial(const ptrdiff_t pairs) {
    if (pairs < 1) {
        return nullptr;
    }

    // Connected strip along x so MPI partitions share nodes (disconnected pairs
    // yield n_ghosts == 0 and abort in mesh_create_parallel).
    const ptrdiff_t n_line  = pairs + 1;
    const ptrdiff_t n_nodes = 2 * n_line + 2 * pairs;
    auto            points  = create_host_buffer<geom_t>(3, static_cast<size_t>(n_nodes));
    auto            elems   = create_host_buffer<idx_t>(5, static_cast<size_t>(2 * pairs));
    auto *const     x       = points->data()[0];
    auto *const     y       = points->data()[1];
    auto *const     z       = points->data()[2];
    for (ptrdiff_t i = 0; i < n_line; ++i) {
        x[i]          = static_cast<geom_t>(i);
        y[i]          = 0;
        z[i]          = 0;
        x[n_line + i] = static_cast<geom_t>(i);
        y[n_line + i] = 1;
        z[n_line + i] = 0;
    }
    const ptrdiff_t apex0 = 2 * n_line;
    for (ptrdiff_t p = 0; p < pairs; ++p) {
        x[apex0 + p]           = static_cast<geom_t>(p) + geom_t(0.5);
        y[apex0 + p]           = geom_t(0.5);
        z[apex0 + p]           = 1;
        x[apex0 + pairs + p]   = static_cast<geom_t>(p) + geom_t(0.5);
        y[apex0 + pairs + p]   = geom_t(0.5);
        z[apex0 + pairs + p]   = -1;
    }
    for (ptrdiff_t p = 0; p < pairs; ++p) {
        const idx_t n00 = static_cast<idx_t>(p);
        const idx_t n10 = static_cast<idx_t>(p + 1);
        const idx_t n01 = static_cast<idx_t>(n_line + p);
        const idx_t n11 = static_cast<idx_t>(n_line + p + 1);
        const idx_t ap  = static_cast<idx_t>(apex0 + p);
        const idx_t am  = static_cast<idx_t>(apex0 + pairs + p);
        const idx_t p0[5] = {n00, n10, n11, n01, ap};
        const idx_t p1[5] = {n00, n01, n11, n10, am};
        const idx_t e0    = static_cast<idx_t>(2 * p);
        for (int d = 0; d < 5; ++d) {
            elems->data()[d][e0 + 0] = p0[d];
            elems->data()[d][e0 + 1] = p1[d];
        }
    }

    std::vector<std::shared_ptr<Mesh::Block>> blocks;
    blocks.push_back(std::make_shared<Mesh::Block>("pyramid", PYRAMID5, elems));
    return std::make_shared<Mesh>(Communicator::self(), blocks, points);
}

static int test_mpi_pyramid_refine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 31;
    }
    comm->broadcast(&token, 1, 0);
    const Path pyr_path = make_tmp_path("smesh_mpi_xf_pyr_refine", token);

    const ptrdiff_t n_pairs = std::max<ptrdiff_t>(2 * comm->size(), 4);
    ptrdiff_t       serial_nnodes    = 0;
    ptrdiff_t       serial_nelements = 0;
    ptrdiff_t       serial_npyr      = 0;
    ptrdiff_t       serial_ntet      = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(pyr_path.to_string());
        auto pyr = create_pyramid_pairs_serial(n_pairs);
        SMESH_TEST_ASSERT(pyr != nullptr);
        SMESH_TEST_EQ(pyr->element_type(0), PYRAMID5);
        auto ref_serial = refine(pyr, 1);
        SMESH_TEST_ASSERT(ref_serial != nullptr);
        SMESH_TEST_EQ(static_cast<int>(ref_serial->n_blocks()), 2);
        SMESH_TEST_EQ(ref_serial->element_type(0), PYRAMID5);
        SMESH_TEST_EQ(ref_serial->element_type(1), TET4);
        SMESH_TEST_EQ(ref_serial->n_elements(0), pyr->n_elements() * (ptrdiff_t)sspyramid_n_pyr(2));
        SMESH_TEST_EQ(ref_serial->n_elements(1), pyr->n_elements() * (ptrdiff_t)sspyramid_n_tet(2));
        serial_nnodes    = ref_serial->n_nodes();
        serial_nelements = ref_serial->n_elements();
        serial_npyr      = ref_serial->n_elements(0);
        serial_ntet      = ref_serial->n_elements(1);
        auto pyr_ss = to_semistructured(2, pyr);
        SMESH_TEST_ASSERT(pyr_ss != nullptr);
        SMESH_TEST_EQ(pyr_ss->element_type(0), semistructured_type(PYRAMID5, 2));
        SMESH_TEST_EQ(pyr_ss->n_nodes(), serial_nnodes);
        SMESH_TEST_ASSERT(pyr->write(pyr_path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->broadcast(&serial_npyr, 1, 0);
    comm->broadcast(&serial_ntet, 1, 0);
    comm->barrier();

    auto pyr = Mesh::create_from_file(comm, pyr_path);
    SMESH_TEST_ASSERT(pyr != nullptr);
    SMESH_TEST_ASSERT(pyr->is_distributed());
    SMESH_TEST_EQ(pyr->element_type(0), PYRAMID5);
    auto refined = refine(pyr, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_ASSERT(refined->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), 2);
    SMESH_TEST_EQ(refined->element_type(0), PYRAMID5);
    SMESH_TEST_EQ(refined->element_type(1), TET4);
    SMESH_TEST_EQ(refined->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(refined->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(refined->block(0)->n_elements(), pyr->block(0)->n_elements() * (ptrdiff_t)sspyramid_n_pyr(2));
    SMESH_TEST_EQ(refined->block(1)->n_elements(), pyr->block(0)->n_elements() * (ptrdiff_t)sspyramid_n_tet(2));
    SMESH_TEST_EQ(refined->block(0)->n_elements_owned(),
                 pyr->block(0)->n_elements_owned() * (ptrdiff_t)sspyramid_n_pyr(2));
    SMESH_TEST_EQ(refined->block(1)->n_elements_owned(),
                 pyr->block(0)->n_elements_owned() * (ptrdiff_t)sspyramid_n_tet(2));
    SMESH_TEST_EQ(check_owned_gids_unique(*refined), SMESH_TEST_SUCCESS);

    ptrdiff_t n_pyr_owned = refined->block(0)->n_elements_owned();
    ptrdiff_t n_tet_owned = refined->block(1)->n_elements_owned();
    ptrdiff_t n_pyr_sum   = 0;
    ptrdiff_t n_tet_sum   = 0;
    SMESH_MPI_CATCH(MPI_Allreduce(&n_pyr_owned, &n_pyr_sum, 1, mpi_type<ptrdiff_t>(), MPI_SUM, comm->get()));
    SMESH_MPI_CATCH(MPI_Allreduce(&n_tet_owned, &n_tet_sum, 1, mpi_type<ptrdiff_t>(), MPI_SUM, comm->get()));
    SMESH_TEST_EQ(n_pyr_sum, serial_npyr);
    SMESH_TEST_EQ(n_tet_sum, serial_ntet);

    if (comm->rank() == 0) {
        std::filesystem::remove_all(pyr_path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

[[maybe_unused]] static std::shared_ptr<Mesh> repeat_mesh_components(const std::shared_ptr<Mesh> &mesh, const ptrdiff_t copies) {
    if (!mesh || copies < 1) {
        return nullptr;
    }
    const int       dim     = mesh->spatial_dimension();
    const ptrdiff_t n_nodes = mesh->n_nodes();
    const geom_t    dx      = geom_t(2);
    auto            points  = create_host_buffer<geom_t>(static_cast<size_t>(dim), static_cast<size_t>(n_nodes * copies));
    for (ptrdiff_t c = 0; c < copies; ++c) {
        for (int d = 0; d < dim; ++d) {
            for (ptrdiff_t i = 0; i < n_nodes; ++i) {
                points->data()[d][c * n_nodes + i] =
                        mesh->points()->data()[d][i] + (d == 0 ? dx * static_cast<geom_t>(c) : geom_t(0));
            }
        }
    }
    std::vector<std::shared_ptr<Mesh::Block>> blocks;
    for (size_t b = 0; b < mesh->n_blocks(); ++b) {
        auto            src = mesh->block(static_cast<block_idx_t>(b));
        const int       nxe = src->n_nodes_per_element();
        const ptrdiff_t n0  = src->n_elements();
        auto            dst = create_host_buffer<idx_t>(static_cast<size_t>(nxe), static_cast<size_t>(n0 * copies));
        for (int d = 0; d < nxe; ++d) {
            for (ptrdiff_t c = 0; c < copies; ++c) {
                const idx_t off = static_cast<idx_t>(c * n_nodes);
                for (ptrdiff_t e = 0; e < n0; ++e) {
                    dst->data()[d][c * n0 + e] = src->elements()->data()[d][e] + off;
                }
            }
        }
        blocks.push_back(std::make_shared<Mesh::Block>(src->name(), src->element_type(), dst));
    }
    return std::make_shared<Mesh>(mesh->comm(), blocks, points);
}

static int test_mpi_hex_dominant_refine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 37;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_hexdom_refine", token);

    ptrdiff_t serial_nnodes    = 0;
    ptrdiff_t serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = repeat_mesh_components(Mesh::create_hex_dominant_serial(Communicator::self()),
                                             std::max<ptrdiff_t>(2 * comm->size(), 4));
        SMESH_TEST_ASSERT(serial != nullptr);
        SMESH_TEST_EQ(static_cast<int>(serial->n_blocks()), 4);
        SMESH_TEST_EQ(serial->element_type(0), HEX8);
        SMESH_TEST_EQ(serial->element_type(1), PYRAMID5);
        SMESH_TEST_EQ(serial->element_type(2), TET4);
        SMESH_TEST_EQ(serial->element_type(3), WEDGE6);
        auto refined = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), 5);
        SMESH_TEST_EQ(refined->element_type(0), HEX8);
        SMESH_TEST_EQ(refined->element_type(1), PYRAMID5);
        SMESH_TEST_EQ(refined->element_type(2), TET4);
        SMESH_TEST_EQ(refined->element_type(3), TET4);
        SMESH_TEST_EQ(refined->element_type(4), WEDGE6);
        SMESH_TEST_EQ(refined->n_elements(0), serial->n_elements(0) * 8);
        SMESH_TEST_EQ(refined->n_elements(1), serial->n_elements(1) * (ptrdiff_t)sspyramid_n_pyr(2));
        SMESH_TEST_EQ(refined->n_elements(2), serial->n_elements(1) * (ptrdiff_t)sspyramid_n_tet(2));
        SMESH_TEST_EQ(refined->n_elements(3), serial->n_elements(2) * 8);
        SMESH_TEST_EQ(refined->n_elements(4), serial->n_elements(3) * 8);
        serial_nnodes    = refined->n_nodes();
        serial_nelements = refined->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(mesh->n_blocks()), 4);

    auto refined = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    SMESH_TEST_ASSERT(refined->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(refined->n_blocks()), 5);
    SMESH_TEST_EQ(refined->element_type(0), HEX8);
    SMESH_TEST_EQ(refined->element_type(1), PYRAMID5);
    SMESH_TEST_EQ(refined->element_type(2), TET4);
    SMESH_TEST_EQ(refined->element_type(3), TET4);
    SMESH_TEST_EQ(refined->element_type(4), WEDGE6);
    SMESH_TEST_EQ(refined->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(refined->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(refined->block(0)->n_elements(), mesh->block(0)->n_elements() * 8);
    SMESH_TEST_EQ(refined->block(1)->n_elements(), mesh->block(1)->n_elements() * (ptrdiff_t)sspyramid_n_pyr(2));
    SMESH_TEST_EQ(refined->block(2)->n_elements(), mesh->block(1)->n_elements() * (ptrdiff_t)sspyramid_n_tet(2));
    SMESH_TEST_EQ(refined->block(3)->n_elements(), mesh->block(2)->n_elements() * 8);
    SMESH_TEST_EQ(refined->block(4)->n_elements(), mesh->block(3)->n_elements() * 8);
    SMESH_TEST_EQ(refined->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned() * 8);
    SMESH_TEST_EQ(refined->block(1)->n_elements_owned(),
                 mesh->block(1)->n_elements_owned() * (ptrdiff_t)sspyramid_n_pyr(2));
    SMESH_TEST_EQ(refined->block(2)->n_elements_owned(),
                 mesh->block(1)->n_elements_owned() * (ptrdiff_t)sspyramid_n_tet(2));
    SMESH_TEST_EQ(refined->block(3)->n_elements_owned(), mesh->block(2)->n_elements_owned() * 8);
    SMESH_TEST_EQ(refined->block(4)->n_elements_owned(), mesh->block(3)->n_elements_owned() * 8);
    SMESH_TEST_EQ(check_owned_gids_unique(*refined), SMESH_TEST_SUCCESS);

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_higher_order_ss_refine_rejected() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 41;
    }
    comm->broadcast(&token, 1, 0);
    const Path hex_path   = make_tmp_path("smesh_mpi_xf_ss_refine", token);
    const Path tet10_path = make_tmp_path("smesh_mpi_xf_tet10_refine", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    if (comm->rank() == 0) {
        std::filesystem::remove_all(hex_path.to_string());
        std::filesystem::remove_all(tet10_path.to_string());
        auto hex = Mesh::create_hex8_cube(Communicator::self(), nx, 2, 2);
        SMESH_TEST_ASSERT(hex != nullptr);
        auto ss = to_semistructured(2, hex);
        SMESH_TEST_ASSERT(ss != nullptr);
        SMESH_TEST_ASSERT(refine(ss, 1) == nullptr);
        SMESH_TEST_ASSERT(hex->write(hex_path) == SMESH_SUCCESS);

        auto tet   = Mesh::create_tet4_cube(Communicator::self(), nx, 2, 2);
        auto tet10 = promote_to(TET10, tet);
        SMESH_TEST_ASSERT(tet10 != nullptr);
        SMESH_TEST_EQ(tet10->element_type(0), TET10);
        SMESH_TEST_ASSERT(refine(tet10, 1) == nullptr);
        SMESH_TEST_ASSERT(tet10->write(tet10_path) == SMESH_SUCCESS);
    }
    comm->barrier();

    auto hex = Mesh::create_from_file(comm, hex_path);
    SMESH_TEST_ASSERT(hex != nullptr);
    auto ss = to_semistructured(2, hex);
    SMESH_TEST_ASSERT(ss != nullptr);
    SMESH_TEST_ASSERT(ss->is_distributed());
    SMESH_TEST_ASSERT(is_semistructured_type(ss->element_type(0)));
    SMESH_TEST_ASSERT(refine(ss, 1) == nullptr);

    auto tet10 = Mesh::create_from_file(comm, tet10_path);
    SMESH_TEST_ASSERT(tet10 != nullptr);
    SMESH_TEST_ASSERT(tet10->is_distributed());
    SMESH_TEST_EQ(tet10->element_type(0), TET10);
    SMESH_TEST_ASSERT(refine(tet10, 1) == nullptr);

    if (comm->rank() == 0) {
        std::filesystem::remove_all(hex_path.to_string());
        std::filesystem::remove_all(tet10_path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

#ifdef SMESH_ENABLE_MPI
static int mpi_promote_check(const char *tag, const int token_off,
                             const std::function<std::shared_ptr<Mesh>()> &make_serial,
                             const enum ElemType                           dst) {
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + token_off;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path(tag, token);

    ptrdiff_t serial_nnodes    = 0;
    ptrdiff_t serial_nelements = 0;
    int       serial_nblocks   = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = make_serial();
        SMESH_TEST_ASSERT(serial != nullptr);
        auto promoted = promote_to(dst, serial);
        SMESH_TEST_ASSERT(promoted != nullptr);
        SMESH_TEST_EQ(promoted->element_type(0), dst);
        SMESH_TEST_EQ(promoted->n_elements(), serial->n_elements());
        serial_nnodes    = promoted->n_nodes();
        serial_nelements = promoted->n_elements();
        serial_nblocks   = static_cast<int>(serial->n_blocks());
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->broadcast(&serial_nblocks, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());

    auto promoted = promote_to(dst, mesh);
    SMESH_TEST_ASSERT(promoted != nullptr);
    SMESH_TEST_ASSERT(promoted->is_distributed());
    SMESH_TEST_EQ(static_cast<int>(promoted->n_blocks()), serial_nblocks);
    SMESH_TEST_EQ(promoted->element_type(0), dst);
    SMESH_TEST_EQ(promoted->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(promoted->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(promoted->n_elements(), mesh->n_elements());
    SMESH_TEST_EQ(promoted->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned());
    SMESH_TEST_EQ(check_owned_gids_unique(*promoted), SMESH_TEST_SUCCESS);

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
}
#endif

static int test_mpi_promote_tet10() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    return mpi_promote_check("smesh_mpi_xf_promote_tet10", 50,
                             [nx]() { return Mesh::create_tet4_cube(Communicator::self(), nx, 2, 2); }, TET10);
#endif
}

static int test_mpi_promote_tet15() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    return mpi_promote_check("smesh_mpi_xf_promote_tet15", 51,
                             [nx]() { return Mesh::create_tet4_cube(Communicator::self(), nx, 2, 2); }, TET15);
#endif
}

static int test_mpi_promote_tri6() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    return mpi_promote_check("smesh_mpi_xf_promote_tri6", 52,
                             [nx]() { return Mesh::create_tri3_square(Communicator::self(), nx, 2); }, TRI6);
#endif
}

static int test_mpi_promote_trishell6() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    return mpi_promote_check("smesh_mpi_xf_promote_trishell6", 53, [nx]() {
        auto tri = create_tri3_square_3d(nx, 2);
        tri->set_element_type(0, TRISHELL3);
        return tri;
    }, TRISHELL6);
#endif
}

static int test_mpi_promote_quad9() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    return mpi_promote_check("smesh_mpi_xf_promote_quad9", 54,
                             [nx]() { return Mesh::create_quad4_square(Communicator::self(), nx, 2); }, QUAD9);
#endif
}

static int test_mpi_promote_quadshell9() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    return mpi_promote_check("smesh_mpi_xf_promote_quadshell9", 55, [nx]() {
        auto quad = create_quad4_square_3d(nx, 2);
        quad->set_element_type(0, QUADSHELL4);
        return quad;
    }, QUADSHELL9);
#endif
}

#ifdef SMESH_ENABLE_MPI
static int gather_sorted_gids(const std::shared_ptr<Communicator> &comm,
                              std::vector<large_idx_t>            local,
                              std::vector<large_idx_t>           *all) {
    const int nloc = static_cast<int>(local.size());
    std::vector<int> counts(static_cast<size_t>(comm->size()), 0);
    SMESH_MPI_CATCH(MPI_Allgather(&nloc, 1, MPI_INT, counts.data(), 1, MPI_INT, comm->get()));
    std::vector<int> displ(static_cast<size_t>(comm->size()), 0);
    int              tot = 0;
    for (int r = 0; r < comm->size(); ++r) {
        displ[static_cast<size_t>(r)] = tot;
        tot += counts[static_cast<size_t>(r)];
    }
    all->assign(static_cast<size_t>(tot), 0);
    SMESH_MPI_CATCH(MPI_Allgatherv(local.data(),
                                   nloc,
                                   mpi_type<large_idx_t>(),
                                   all->data(),
                                   counts.data(),
                                   displ.data(),
                                   mpi_type<large_idx_t>(),
                                   comm->get()));
    std::sort(all->begin(), all->end());
    all->erase(std::unique(all->begin(), all->end()), all->end());
    return SMESH_SUCCESS;
}

static std::vector<large_idx_t> owned_nodeset_gids(const Mesh &mesh, const Nodeset &ns) {
    std::vector<large_idx_t> g;
    if (!mesh.is_distributed() || !mesh.distributed()) {
        const idx_t *ids = ns.nodes()->data();
        g.resize(static_cast<size_t>(ns.size()));
        for (ptrdiff_t i = 0; i < ns.size(); ++i) {
            g[static_cast<size_t>(i)] = static_cast<large_idx_t>(ids[i]);
        }
        return g;
    }
    auto               dist    = mesh.distributed();
    const ptrdiff_t    n_owned = dist->n_nodes_owned();
    const large_idx_t *map     = dist->node_mapping()->data();
    const idx_t       *ids     = ns.nodes()->data();
    for (ptrdiff_t i = 0; i < ns.size(); ++i) {
        const idx_t lid = ids[i];
        if (lid >= 0 && (ptrdiff_t)lid < n_owned) {
            g.push_back(map[lid]);
        }
    }
    return g;
}
#endif

static int test_mpi_promote_hex27() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    return mpi_promote_check("smesh_mpi_xf_promote_hex27", 57,
                             [nx]() { return Mesh::create_hex8_cube(Communicator::self(), nx, 2, 2); }, HEX27);
#endif
}

static int test_mpi_hex_promote_refine_nodeset() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }
    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 70;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_hex_sets", token);
    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);

    ptrdiff_t serial_promote_n = 0;
    ptrdiff_t serial_refine_n  = 0;
    std::vector<large_idx_t> serial_promote_gids;
    std::vector<large_idx_t> serial_refine_gids;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = Mesh::create_hex8_cube(Communicator::self(), nx, 2, 2);
        auto left   = Sideset::create_from_selector(
            serial, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
        SMESH_TEST_EQ(left.size(), static_cast<size_t>(1));
        serial->add_sideset("left", left[0]);
        auto ns_buf = create_nodeset_from_sideset(serial, left[0]);
        serial->add_nodeset("left_nodes", Nodeset::create(serial->comm(), ns_buf));
        auto promoted = promote_to(HEX27, serial);
        SMESH_TEST_ASSERT(promoted != nullptr);
        serial_promote_gids = owned_nodeset_gids(*promoted, *promoted->nodesets("left_nodes")[0]);
        std::sort(serial_promote_gids.begin(), serial_promote_gids.end());
        serial_promote_n = static_cast<ptrdiff_t>(serial_promote_gids.size());
        auto refined = refine(serial, 1);
        SMESH_TEST_ASSERT(refined != nullptr);
        serial_refine_gids = owned_nodeset_gids(*refined, *refined->nodesets("left_nodes")[0]);
        std::sort(serial_refine_gids.begin(), serial_refine_gids.end());
        serial_refine_n = static_cast<ptrdiff_t>(serial_refine_gids.size());
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_promote_n, 1, 0);
    comm->broadcast(&serial_refine_n, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    auto promoted = promote_to(HEX27, mesh);
    SMESH_TEST_ASSERT(promoted != nullptr);
    SMESH_TEST_EQ(promoted->element_type(0), HEX27);
    SMESH_TEST_EQ(promoted->sidesets("left").size(), static_cast<size_t>(1));
    std::vector<large_idx_t> all_p;
    SMESH_TEST_EQ(gather_sorted_gids(comm, owned_nodeset_gids(*promoted, *promoted->nodesets("left_nodes")[0]), &all_p),
                  SMESH_SUCCESS);
    SMESH_TEST_EQ(static_cast<ptrdiff_t>(all_p.size()), serial_promote_n);

    auto refined = refine(mesh, 1);
    SMESH_TEST_ASSERT(refined != nullptr);
    std::vector<large_idx_t> all_r;
    SMESH_TEST_EQ(gather_sorted_gids(comm, owned_nodeset_gids(*refined, *refined->nodesets("left_nodes")[0]), &all_r),
                  SMESH_SUCCESS);
    SMESH_TEST_EQ(static_cast<ptrdiff_t>(all_r.size()), serial_refine_n);

    if (comm->rank() == 0) {
        SMESH_TEST_ASSERT(all_p == serial_promote_gids);
        SMESH_TEST_ASSERT(all_r == serial_refine_gids);
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_promote_tet10_multiblock() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    return mpi_promote_check("smesh_mpi_xf_promote_tet10_mb", 56, [nx]() {
        auto hex = Mesh::create_hex8_checkerboard_cube(Communicator::self(), nx, 2, 2);
        return convert_to(TET4, hex);
    }, TET10);
#endif
}

static int test_mpi_quad_extrude() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 1;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_quad_extrude", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    const ptrdiff_t ny = 2;
    ptrdiff_t       serial_nnodes    = 0;
    ptrdiff_t       serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = create_quad4_square_3d(nx, ny);
        SMESH_TEST_ASSERT(serial != nullptr);
        auto extruded = extrude(serial, 1.0, 2);
        SMESH_TEST_ASSERT(extruded != nullptr);
        serial_nnodes    = extruded->n_nodes();
        serial_nelements = extruded->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());

    auto extruded = extrude(mesh, 1.0, 2);
    SMESH_TEST_ASSERT(extruded != nullptr);
    SMESH_TEST_ASSERT(extruded->is_distributed());
    SMESH_TEST_EQ(extruded->element_type(0), HEX8);
    SMESH_TEST_EQ(extruded->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(extruded->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(check_owned_gids_unique(*extruded), SMESH_TEST_SUCCESS);

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_clone_convert() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 2;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_clone_convert", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    ptrdiff_t       serial_nnodes    = 0;
    ptrdiff_t       serial_nelements = 0;
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = Mesh::create_hex8_cube(Communicator::self(), nx, 2, 2);
        SMESH_TEST_ASSERT(serial != nullptr);
        auto serial_tet = convert_to(TET4, serial);
        SMESH_TEST_ASSERT(serial_tet != nullptr);
        serial_nnodes    = serial_tet->n_nodes();
        serial_nelements = serial_tet->n_elements();
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->broadcast(&serial_nnodes, 1, 0);
    comm->broadcast(&serial_nelements, 1, 0);
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->is_distributed());

    auto cloned = mesh->clone();
    SMESH_TEST_ASSERT(cloned != nullptr);
    SMESH_TEST_ASSERT(cloned->is_distributed());
    SMESH_TEST_EQ(cloned->distributed()->n_nodes_global(), mesh->distributed()->n_nodes_global());
    SMESH_TEST_EQ(cloned->distributed()->n_elements_global(), mesh->distributed()->n_elements_global());
    SMESH_TEST_EQ(cloned->n_nodes(), mesh->n_nodes());
    SMESH_TEST_EQ(cloned->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned());
    SMESH_TEST_EQ(check_owned_gids_unique(*cloned), SMESH_TEST_SUCCESS);

    auto coarse_ss = Sideset::create_from_plane(mesh, 1, 0, 0, 0);
    SMESH_TEST_ASSERT(!coarse_ss.empty());
    mesh->add_sideset("left", coarse_ss[0]);
    auto ns_buf = create_nodeset_from_sideset(mesh, coarse_ss[0]);
    SMESH_TEST_ASSERT(ns_buf != nullptr);
    mesh->add_nodeset("left_nodes", Nodeset::create(mesh->comm(), ns_buf));
    auto coarse_gids = owned_nodeset_gids(*mesh, *mesh->nodesets("left_nodes")[0]);
    std::sort(coarse_gids.begin(), coarse_gids.end());

    auto tet = convert_to(TET4, mesh);
    SMESH_TEST_ASSERT(tet != nullptr);
    SMESH_TEST_ASSERT(tet->is_distributed());
    SMESH_TEST_EQ(tet->element_type(0), TET4);
    SMESH_TEST_EQ(tet->block(0)->name(), mesh->block(0)->name());
    SMESH_TEST_EQ(tet->distributed()->n_nodes_global(), serial_nnodes);
    SMESH_TEST_EQ(tet->distributed()->n_elements_global(), serial_nelements);
    SMESH_TEST_EQ(tet->distributed()->n_elements_global(), mesh->distributed()->n_elements_global() * 24);
    SMESH_TEST_EQ(tet->block(0)->n_elements_owned(), mesh->block(0)->n_elements_owned() * 24);
    SMESH_TEST_EQ(check_owned_gids_unique(*tet), SMESH_TEST_SUCCESS);
    SMESH_TEST_EQ(tet->sidesets("left").size(), static_cast<size_t>(1));
    SMESH_TEST_EQ(tet->sidesets("left")[0]->size(), coarse_ss[0]->size() * 4);
    SMESH_TEST_EQ(tet->sidesets("left")[0]->block_id(), coarse_ss[0]->block_id());
    auto fine_gids = owned_nodeset_gids(*tet, *tet->nodesets("left_nodes")[0]);
    std::sort(fine_gids.begin(), fine_gids.end());
    SMESH_TEST_ASSERT(fine_gids == coarse_gids);

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_ss_derefine() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 3;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_xf_derefine", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = Mesh::create_hex8_cube(Communicator::self(), nx, 2, 2);
        SMESH_TEST_ASSERT(serial != nullptr);
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    const ptrdiff_t n_coarse = mesh->distributed()->n_nodes_global();

    auto ss = to_semistructured(2, mesh);
    SMESH_TEST_ASSERT(ss != nullptr);
    SMESH_TEST_ASSERT(ss->is_distributed());

    auto coarse = derefine(ss, 1);
    SMESH_TEST_ASSERT(coarse != nullptr);
    SMESH_TEST_ASSERT(coarse->is_distributed());
    SMESH_TEST_EQ(coarse->distributed()->n_nodes_global(), n_coarse);
    SMESH_TEST_EQ(coarse->distributed()->n_elements_global(), mesh->distributed()->n_elements_global());
    SMESH_TEST_EQ(check_owned_gids_unique(*coarse), SMESH_TEST_SUCCESS);

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_mesh_sideset_io() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 11;
    }
    comm->broadcast(&token, 1, 0);
    const Path path  = make_tmp_path("smesh_mpi_mesh_ss", token);
    const Path path2 = make_tmp_path("smesh_mpi_mesh_ss_w", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        std::filesystem::remove_all(path2.to_string());
        auto serial = Mesh::create_hex8_cube(Communicator::self(), nx, 2, 2);
        SMESH_TEST_ASSERT(serial != nullptr);
        auto left = Sideset::create_from_selector(
                serial, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
        SMESH_TEST_EQ(left.size(), static_cast<size_t>(1));
        serial->add_sideset("left", left[0]);
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    auto loaded = mesh->sidesets("left");
    SMESH_TEST_EQ(loaded.size(), static_cast<size_t>(1));

    auto recreated = Sideset::create_from_selector(
            mesh, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
    SMESH_TEST_EQ(recreated.size(), static_cast<size_t>(1));
    SMESH_TEST_EQ(loaded[0]->block_id(), recreated[0]->block_id());
    SMESH_TEST_EQ(loaded[0]->size(), recreated[0]->size());

    std::vector<std::pair<element_idx_t, i16>> keys_loaded(static_cast<size_t>(loaded[0]->size()));
    std::vector<std::pair<element_idx_t, i16>> keys_recreated(
            static_cast<size_t>(recreated[0]->size()));
    for (ptrdiff_t i = 0; i < loaded[0]->size(); ++i) {
        keys_loaded[static_cast<size_t>(i)] =
                std::make_pair(loaded[0]->parent()->data()[i], loaded[0]->lfi()->data()[i]);
        keys_recreated[static_cast<size_t>(i)] =
                std::make_pair(recreated[0]->parent()->data()[i], recreated[0]->lfi()->data()[i]);
    }
    std::sort(keys_loaded.begin(), keys_loaded.end());
    std::sort(keys_recreated.begin(), keys_recreated.end());
    for (size_t i = 0; i < keys_loaded.size(); ++i) {
        SMESH_TEST_EQ(keys_loaded[i].first, keys_recreated[i].first);
        SMESH_TEST_EQ(keys_loaded[i].second, keys_recreated[i].second);
    }

    SMESH_TEST_ASSERT(mesh->write(path2) == SMESH_SUCCESS);
    auto mesh2 = Mesh::create_from_file(comm, path2);
    SMESH_TEST_ASSERT(mesh2 != nullptr);
    auto loaded2 = mesh2->sidesets("left");
    SMESH_TEST_EQ(loaded2.size(), static_cast<size_t>(1));
    SMESH_TEST_EQ(loaded2[0]->size(), loaded[0]->size());
    SMESH_TEST_EQ(comm->sum(static_cast<i64>(loaded[0]->size())),
                  comm->sum(static_cast<i64>(recreated[0]->size())));

    auto cloned = mesh->clone();
    SMESH_TEST_ASSERT(cloned != nullptr);
    SMESH_TEST_EQ(cloned->sidesets("left").size(), static_cast<size_t>(1));
    SMESH_TEST_EQ(cloned->sidesets("left")[0]->size(), loaded[0]->size());

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        std::filesystem::remove_all(path2.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_write_with_xdmf() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 17;
    }
    comm->broadcast(&token, 1, 0);
    const Path path  = make_tmp_path("smesh_mpi_write_xdmf", token);
    const Path pathx = make_tmp_path("smesh_mpi_write_xdmf_out", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        std::filesystem::remove_all(pathx.to_string());
        auto serial = Mesh::create_hex8_cube(Communicator::self(), nx, 2, 2);
        SMESH_TEST_ASSERT(serial != nullptr);
        auto left = Sideset::create_from_selector(
                serial, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
        SMESH_TEST_EQ(left.size(), static_cast<size_t>(1));
        serial->add_sideset("left", left[0]);
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    SMESH_TEST_ASSERT(mesh->write_with_xdmf(pathx) == SMESH_SUCCESS);

    if (comm->rank() == 0) {
        SMESH_TEST_ASSERT((pathx / "mesh.xdmf").exists());
        const Path aos =
                pathx / (std::string("connectivity.") + std::string(TypeToString<idx_t>::value()));
        SMESH_TEST_ASSERT(aos.exists());
        FILE *fp = fopen(aos.c_str(), "rb");
        SMESH_TEST_ASSERT(fp != nullptr);
        fseek(fp, 0, SEEK_END);
        const long nbytes = ftell(fp);
        fclose(fp);
        SMESH_TEST_EQ(nbytes,
                      (long)mesh->distributed()->n_elements_global() * 8L * (long)sizeof(idx_t));
        const Path surf = pathx / "sidesets" / "left" /
                          (std::string("surface.") + std::string(TypeToString<idx_t>::value()));
        SMESH_TEST_ASSERT(surf.exists());
        std::ifstream xdmf((pathx / "mesh.xdmf").to_string());
        std::string xml((std::istreambuf_iterator<char>(xdmf)), std::istreambuf_iterator<char>());
        SMESH_TEST_ASSERT(xml.find("Hexahedron") != std::string::npos);
        SMESH_TEST_ASSERT(xml.find("Quadrilateral") != std::string::npos);
        std::filesystem::remove_all(path.to_string());
        std::filesystem::remove_all(pathx.to_string());
    }
    comm->barrier();
    return SMESH_TEST_SUCCESS;
#endif
}

static int test_mpi_mesh_edgeset_nodeset_io() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 17;
    }
    comm->broadcast(&token, 1, 0);
    const Path path = make_tmp_path("smesh_mpi_mesh_en", token);

    const ptrdiff_t nx = std::max<ptrdiff_t>(2 * comm->size(), 4);
    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
        auto serial = Mesh::create_hex8_cube(Communicator::self(), nx, 2, 2);
        SMESH_TEST_ASSERT(serial != nullptr);
        const ptrdiff_t n_e = serial->n_elements(0);
        auto parent = create_host_buffer<element_idx_t>((size_t)n_e);
        auto lei    = create_host_buffer<i16>((size_t)n_e);
        for (ptrdiff_t i = 0; i < n_e; ++i) {
            parent->data()[i] = (element_idx_t)i;
            lei->data()[i]    = 0;
        }
        serial->add_edgeset("e0", Edgeset::create(serial->comm(), parent, lei, 0));
        auto left = Sideset::create_from_selector(
                serial, [](const geom_t x, const geom_t, const geom_t) { return x < 1e-12; });
        auto ns_buf = create_nodeset_from_sideset(serial, left[0]);
        serial->add_nodeset("left_nodes", Nodeset::create(serial->comm(), ns_buf));
        SMESH_TEST_ASSERT(serial->write(path) == SMESH_SUCCESS);
    }
    comm->barrier();

    auto mesh = Mesh::create_from_file(comm, path);
    SMESH_TEST_ASSERT(mesh != nullptr);
    auto loaded_e = mesh->edgesets("e0");
    SMESH_TEST_EQ(loaded_e.size(), static_cast<size_t>(1));
    SMESH_TEST_ASSERT(comm->sum(static_cast<i64>(loaded_e[0]->size())) > 0);

    auto loaded_n = mesh->nodesets("left_nodes");
    SMESH_TEST_EQ(loaded_n.size(), static_cast<size_t>(1));
    SMESH_TEST_ASSERT(comm->sum(static_cast<i64>(loaded_n[0]->size())) > 0);

    auto cloned = mesh->clone();
    SMESH_TEST_EQ(cloned->edgesets("e0").size(), static_cast<size_t>(1));
    SMESH_TEST_EQ(cloned->nodesets("left_nodes").size(), static_cast<size_t>(1));

    if (comm->rank() == 0) {
        std::filesystem::remove_all(path.to_string());
    }
    return SMESH_TEST_SUCCESS;
#endif
}

#ifdef SMESH_ENABLE_MPI
/// Nodes a rank owns without all their elements (its rows of an operator would miss some), elements
/// said not to be shared with a node of another rank, and nodes of other ranks that are not among the ghosts
/// though an own element has them, or are without one; summed over the ranks.
static ptrdiff_t count_incomplete_nodes(const Mesh &mesh) {
    auto               dist    = mesh.distributed();
    const ptrdiff_t    n_owned = dist->n_nodes_owned();
    const large_idx_t *map     = dist->node_mapping()->data();
    std::vector<int>   everywhere(static_cast<size_t>(dist->n_nodes_global()), 0);
    std::vector<int>   here(static_cast<size_t>(mesh.n_nodes()), 0);
    std::vector<char>  in_own(static_cast<size_t>(mesh.n_nodes()), 0);
    ptrdiff_t          bad = 0;
    for (size_t b = 0; b < mesh.n_blocks(); ++b) {
        auto block = mesh.block(b);
        auto elems = block->elements()->data();
        for (int d = 0; d < block->n_nodes_per_element(); ++d) {
            for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                const idx_t node = elems[d][e];
                here[static_cast<size_t>(node)]++;
                if (e < block->n_elements_owned()) everywhere[static_cast<size_t>(map[node])]++;
                if (e < block->n_elements_owned()) in_own[static_cast<size_t>(node)] = 1;
                if (e < block->n_elements_owned_not_shared()) bad += node >= n_owned;
            }
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, everywhere.data(), static_cast<int>(everywhere.size()), MPI_INT, MPI_SUM, mesh.comm()->get());
    for (ptrdiff_t i = 0; i < n_owned; ++i) {
        bad += here[static_cast<size_t>(i)] != everywhere[static_cast<size_t>(map[i])];
    }
    for (ptrdiff_t i = n_owned; i < mesh.n_nodes(); ++i) {
        bad += (i < n_owned + dist->n_nodes_ghosts()) != (in_own[static_cast<size_t>(i)] != 0);
    }
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, mpi_type<ptrdiff_t>(), MPI_SUM, mesh.comm()->get());
    return bad;
}

#endif

/// The blocks' elements in the order of the file, or in an order without locality; `split`: one block in
/// two, so that the elements' numbers do not grow with the ranks.
static std::shared_ptr<Mesh> arranged(const std::shared_ptr<Mesh> &mesh, const bool scattered, const bool split) {
    std::vector<std::shared_ptr<Mesh::Block>> blocks;
    for (auto &src : mesh->blocks()) {
        const ptrdiff_t        n = src->n_elements();
        std::vector<ptrdiff_t> order(static_cast<size_t>(n));
        for (ptrdiff_t e = 0; e < n; ++e) order[static_cast<size_t>(e)] = e;
        if (scattered) {
            unsigned state = 1;
            for (ptrdiff_t e = n - 1; e > 0; --e) {
                state = state * 1664525u + 1013904223u;
                std::swap(order[static_cast<size_t>(e)], order[static_cast<size_t>((state >> 8) % static_cast<unsigned>(e + 1))]);
            }
        }
        const ptrdiff_t cut[3] = {0, split ? n / 2 : n, n};
        for (int part = 0; part < (split ? 2 : 1); ++part) {
            const ptrdiff_t m     = cut[part + 1] - cut[part];
            auto            elems = create_host_buffer<idx_t>(static_cast<size_t>(src->n_nodes_per_element()), static_cast<size_t>(m));
            for (int d = 0; d < src->n_nodes_per_element(); ++d) {
                for (ptrdiff_t e = 0; e < m; ++e) {
                    elems->data()[d][e] = src->elements()->data()[d][order[static_cast<size_t>(cut[part] + e)]];
                }
            }
            blocks.push_back(std::make_shared<Mesh::Block>(src->name() + std::to_string(part), src->element_type(), elems));
        }
    }
    return std::make_shared<Mesh>(Communicator::self(), blocks, mesh->points());
}

/// The new nodes on edges and faces belong to a rank with all their elements, whatever the order of the
/// elements and however they are split into blocks.
static int test_mpi_owned_nodes_are_complete() {
#ifndef SMESH_ENABLE_MPI
    return SMESH_TEST_SUCCESS;
#else
    auto comm = Communicator::world();
    if (comm->size() < 2) {
        return SMESH_TEST_SUCCESS;
    }
    using Transform = std::pair<std::string, std::function<std::shared_ptr<Mesh>(const std::shared_ptr<Mesh> &)>>;
    using Source    = std::pair<std::string, std::function<std::shared_ptr<Mesh>()>>;

    auto      self  = Communicator::self();
    Transform ss2   = {"semistructured level 2", [](const std::shared_ptr<Mesh> &m) { return to_semistructured(2, m); }};
    Transform ss4   = {"semistructured level 4", [](const std::shared_ptr<Mesh> &m) { return to_semistructured(4, m, true, false); }};
    Transform finer = {"refined", [](const std::shared_ptr<Mesh> &m) { return refine(m, 1); }};
    auto      higher = [](const ElemType type) {
        return Transform{type_to_string(type), [type](const std::shared_ptr<Mesh> &m) { return promote_to(type, m); }};
    };
    Transform thick = {"extruded", [](const std::shared_ptr<Mesh> &m) { return extrude(m, 1.0, 2); }};
    Transform tets = {"HEX8 to TET4", [](const std::shared_ptr<Mesh> &m) { return convert_to(TET4, m); }};

    const std::vector<std::pair<Source, std::vector<Transform>>> cases = {
            {{"HEX8", [&] { return Mesh::create_hex8_cube(self, 6, 5, 4); }}, {ss2, ss4, finer, higher(HEX27), tets}},
            {{"TET4", [&] { return Mesh::create_tet4_cube(self, 4, 3, 3); }}, {ss2, ss4, finer, higher(TET10), higher(TET15)}},
            {{"TRI3", [&] { return create_tri3_square_3d(8, 7); }}, {finer, higher(TRI6), thick}},
            {{"QUAD4", [&] { return create_quad4_square_3d(8, 7); }}, {ss2, ss4, finer, higher(QUAD9), thick}},
            {{"WEDGE6", [&] { return extrude(create_tri3_square_3d(5, 4), 1.0, 3); }}, {ss2, ss4, finer}},
            {{"hex-dominant", [&] { return repeat_mesh_components(Mesh::create_hex_dominant_serial(self), 8); }}, {ss2, ss4, finer}}};

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 7919;
    }
    comm->broadcast(&token, 1, 0);

    int failures = 0, id = 0;
    for (const auto &c : cases) {
        for (const bool split : {false, true}) {
            for (const bool scattered : {false, true}) {
                const Path path = make_tmp_path(("smesh_mpi_complete_" + std::to_string(id++)).c_str(), token);
                if (comm->rank() == 0) {
                    std::filesystem::remove_all(path.to_string());
                    SMESH_TEST_ASSERT(arranged(c.first.second(), scattered, split)->write(path) == SMESH_SUCCESS);
                }
                comm->barrier();
                auto mesh = Mesh::create_from_file(comm, path);
                SMESH_TEST_ASSERT(mesh != nullptr);
                SMESH_TEST_EQ(count_incomplete_nodes(*mesh), ptrdiff_t(0));
                for (const auto &t : c.second) {
                    auto out = t.second(mesh);
                    SMESH_TEST_ASSERT(out != nullptr);
                    SMESH_TEST_EQ(check_owned_gids_unique(*out), SMESH_TEST_SUCCESS);
                    const ptrdiff_t n = count_incomplete_nodes(*out);
                    failures += n != 0;
                    if (n != 0 && comm->rank() == 0) {
                        std::printf("%s%s%s, %s: %ld nodes without all their elements, or out of place\n",
                                    c.first.first.c_str(),
                                    split ? " in split blocks" : "",
                                    scattered ? ", scattered" : "",
                                    t.first.c_str(),
                                    static_cast<long>(n));
                    }
                }
                comm->barrier();
                if (comm->rank() == 0) {
                    std::filesystem::remove_all(path.to_string());
                }
            }
        }
    }
    SMESH_TEST_EQ(failures, 0);
    return SMESH_TEST_SUCCESS;
#endif
}

/// A side by its corners' numbers in the whole mesh, in their order; -1 for the fourth of a triangle.
using SideGids = std::array<large_idx_t, 4>;

static SideGids sorted(SideGids side) {
    std::sort(side.begin(), side.end());
    return side;
}

/// The coordinates of all nodes, and the sides of all ranks' own elements.
struct WholeMesh {
    std::vector<double>   x;
    std::vector<SideGids> sides;

    explicit WholeMesh(Mesh &mesh) {
        const bool         mpi   = mesh.is_distributed();
        const large_idx_t *map   = mpi ? mesh.distributed()->node_mapping()->data() : nullptr;
        const ptrdiff_t    n_all = mpi ? mesh.distributed()->n_nodes_global() : mesh.n_nodes();
        const ptrdiff_t    n_own = mpi ? mesh.distributed()->n_nodes_owned() : mesh.n_nodes();
        x.assign(static_cast<size_t>(3 * n_all), 0);
        for (ptrdiff_t i = 0; i < n_own; ++i) {
            for (int d = 0; d < 3; ++d) x[static_cast<size_t>(3 * (map ? map[i] : i) + d)] = mesh.points()->data()[d][i];
        }
        for (size_t b = 0; b < mesh.n_blocks(); ++b) {
            const ptrdiff_t n = mpi ? mesh.block(b)->n_elements_owned() : mesh.block(b)->n_elements();
            for (ptrdiff_t e = 0; e < n; ++e) {
                const auto type = mesh.block(b)->element_type();
                for (int s = 0; s < elem_num_sides(is_semistructured_type(type) ? ss_source_family(type) : type); ++s) add(mesh, b, e, s);
            }
        }
        gather(mesh);
    }

    void add(Mesh &mesh, const size_t b, const ptrdiff_t e, const int s) {
        const large_idx_t *map = mesh.is_distributed() ? mesh.distributed()->node_mapping()->data() : nullptr;
        const auto         type   = mesh.block(b)->element_type();
        const auto         family = is_semistructured_type(type) ? ss_source_family(type) : type;
        int                corners[8] = {0, 1, 2, 3, 4, 5, 6, 7}, n_corners = 0;
        if (is_semistructured_type(type)) ss_source_family_corners(family, semistructured_level(type), corners, &n_corners);
        LocalSideTable lst;
        lst.fill(family);
        SideGids side = {-1, -1, -1, -1};
        for (int k = 0; k < lst.nnxs_side[s]; ++k) {
            const idx_t node             = mesh.block(b)->elements()->data()[corners[lst(s, k)]][e];
            side[static_cast<size_t>(k)] = map ? map[node] : node;
        }
        sides.push_back(side);
    }

    void gather(Mesh &mesh) {
#ifdef SMESH_ENABLE_MPI
        if (!mesh.is_distributed()) return;
        MPI_Comm comm = mesh.comm()->get();
        MPI_Allreduce(MPI_IN_PLACE, x.data(), static_cast<int>(x.size()), MPI_DOUBLE, MPI_SUM, comm);
        gather_sides(comm);
#endif
    }

#ifdef SMESH_ENABLE_MPI
    void gather_sides(MPI_Comm comm) {
        int size = 1, n = static_cast<int>(4 * sides.size());
        MPI_Comm_size(comm, &size);
        std::vector<int> count(static_cast<size_t>(size)), at(static_cast<size_t>(size) + 1, 0);
        MPI_Allgather(&n, 1, MPI_INT, count.data(), 1, MPI_INT, comm);
        for (size_t r = 0; r < count.size(); ++r) at[r + 1] = at[r] + count[r];
        std::vector<SideGids> all(static_cast<size_t>(at.back() / 4));
        MPI_Allgatherv(sides.data(), n, mpi_type<large_idx_t>(), all.data(), count.data(), at.data(), mpi_type<large_idx_t>(), comm);
        sides.swap(all);
    }
#endif

    /// The sides that no other element has. Two triangles and the quadrilateral they lie on have each other.
    std::vector<SideGids> open_sides() const {
        std::map<SideGids, std::pair<int, SideGids>> count;
        for (const auto &side : sides) {
            auto &c = count[sorted(side)];
            c.first++;
            c.second = side;
        }
        const auto open = [&](const SideGids &side) {
            const auto it = count.find(sorted(side));
            return it != count.end() && it->second.first == 1;
        };
        std::set<SideGids>    met;
        std::vector<SideGids> ret;
        for (const auto &c : count) {
            const SideGids q = c.second.second;
            if (c.second.first != 1 || q[3] < 0) continue;
            const SideGids halves[2][2] = {{{q[0], q[1], q[2], -1}, {q[0], q[2], q[3], -1}}, {{q[1], q[2], q[3], -1}, {q[1], q[3], q[0], -1}}};
            for (const auto &h : halves) {
                if (open(h[0]) && open(h[1])) met.insert({c.first, sorted(h[0]), sorted(h[1])});
            }
        }
        for (const auto &c : count) {
            if (c.second.first == 1 && !met.count(c.first)) ret.push_back(c.second.second);
        }
        return ret;
    }

    /// Area of the sides, and the volume inside of them if they are closed.
    std::array<double, 2> measure(const std::vector<SideGids> &of) const {
        std::array<double, 2> ret = {0, 0};
        for (const auto &q : of) {
            for (int half = 0; half < (q[3] < 0 ? 1 : 2); ++half) {
                const double *const a = &x[static_cast<size_t>(3 * q[0])];
                const double *const b = &x[static_cast<size_t>(3 * q[static_cast<size_t>(1 + half)])];
                const double *const c = &x[static_cast<size_t>(3 * q[static_cast<size_t>(2 + half)])];
                double              n[3];
                for (int d = 0; d < 3; ++d) {
                    const int i = (d + 1) % 3, j = (d + 2) % 3;
                    n[d] = ((b[i] - a[i]) * (c[j] - a[j]) - (b[j] - a[j]) * (c[i] - a[i])) / 2;
                }
                ret[0] += std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
                ret[1] += (a[0] * n[0] + a[1] * n[1] + a[2] * n[2]) / 3;
            }
        }
        return ret;
    }
};

/// Whether the elements of two meshes, taken block after block, are of the same types and have their nodes at the
/// same places.
static bool same_elements(Mesh &a, Mesh &b) {
    for (size_t k = 0; k < std::min(a.n_blocks(), b.n_blocks()); ++k) {
        if (a.element_type(static_cast<block_idx_t>(k)) != b.element_type(static_cast<block_idx_t>(k))) return false;
    }
    const auto places = [](Mesh &mesh) {
        std::vector<geom_t> ret;
        for (size_t k = 0; k < mesh.n_blocks(); ++k) {
            auto block = mesh.block(k);
            for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                for (int i = 0; i < block->n_nodes_per_element(); ++i) {
                    for (int d = 0; d < mesh.spatial_dimension(); ++d) ret.push_back(mesh.points()->data()[d][block->elements()->data()[i][e]]);
                }
            }
        }
        return ret;
    };
    return a.n_nodes() == b.n_nodes() && places(a) == places(b);
}

/// An element of level 1 has the corners of the linear one, in lattice order.
static int test_refine_level_one_types() {
    auto self  = Communicator::self();
    auto shell = create_quad4_square_3d(3, 2);
    shell->block(0)->set_element_type(QUADSHELL4);
    SMESH_TEST_EQ(to_semistructured(2, shell)->element_type(0), PROTEUS_QUADSHELL9);
    for (const int level : {1, 2, 3, 4}) {
        auto hex  = to_semistructured(level, Mesh::create_cube(self, HEX8, 3, 2, 2));
        auto hex1 = to_semistructured(level, Mesh::create_cube(self, PROTEUS_HEX8, 3, 2, 2));
        SMESH_TEST_ASSERT(hex && hex1 && same_elements(*hex, *hex1));
        for (const auto &mesh : {shell,
                                 Mesh::create_square(self, QUAD4, 3, 2),
                                 Mesh::create_cube(self, TET4, 2, 2, 2),
                                 extrude(Mesh::create_tri3_square(self, 2, 2), 1, 2),
                                 arranged(Mesh::create_cube(self, HEX8, 3, 2, 2), false, true)}) {
            auto once  = to_semistructured(level, mesh);
            auto twice = to_semistructured(level, to_semistructured(1, mesh));
            SMESH_TEST_ASSERT(once && twice && same_elements(*once, *twice));
        }
    }
    // Refined already: refused
    SMESH_TEST_ASSERT(!to_semistructured(2, to_semistructured(2, Mesh::create_cube(self, HEX8, 2, 2, 2))));
    return SMESH_TEST_SUCCESS;
}

/// The graph couples the nodes of the micro elements, whatever the element and the number of blocks.
static int test_graph_of_refined_meshes() {
    auto self = Communicator::self();
    const std::vector<std::shared_ptr<Mesh>> meshes = {Mesh::create_cube(self, HEX8, 3, 2, 2),
                                                       Mesh::create_tet4_cube(self, 2, 2, 2),
                                                       extrude(Mesh::create_tri3_square(self, 2, 2), 1, 2),
                                                       Mesh::create_square(self, QUAD4, 3, 2),
                                                       Mesh::create_hex8_tet4_cube(self, 2, 2, 2),
                                                       Mesh::create_hex_dominant_serial(self)};
    for (const auto &mesh : meshes) {
        for (const int level : {1, 2, 4}) {
            for (const bool split : {false, true}) {
                if (split && mesh->n_blocks() > 1) continue;
                auto ss = to_semistructured(level, split ? arranged(mesh, false, true) : mesh);
                SMESH_TEST_ASSERT(ss != nullptr);
                std::vector<std::set<idx_t>> rows(static_cast<size_t>(ss->n_nodes()));
                auto                         linear = ss_to_linear(ss);
                for (size_t b = 0; b < linear->n_blocks(); ++b) {
                    auto       block = linear->block(b);
                    const auto nodes = block->elements()->data();
                    for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                        for (int i = 0; i < block->n_nodes_per_element(); ++i) {
                            for (int j = 0; j < block->n_nodes_per_element(); ++j) rows[nodes[i][e]].insert(nodes[j][e]);
                        }
                    }
                }
                auto graph = ss->node_to_node_graph();
                auto upper = ss->node_to_node_graph_upper_triangular();
                SMESH_TEST_ASSERT(graph && upper);
                SMESH_TEST_EQ(graph->n_nodes(), ss->n_nodes());
                SMESH_TEST_EQ(upper->n_nodes(), ss->n_nodes());
                for (ptrdiff_t i = 0; i < ss->n_nodes(); ++i) {
                    const auto &row   = rows[static_cast<size_t>(i)];
                    const auto  begin = graph->rowptr()->data();
                    const auto  right = upper->rowptr()->data();
                    SMESH_TEST_ASSERT(std::vector<idx_t>(row.begin(), row.end()) ==
                                      std::vector<idx_t>(graph->colidx()->data() + begin[i], graph->colidx()->data() + begin[i + 1]));
                    SMESH_TEST_ASSERT(std::vector<idx_t>(row.upper_bound(static_cast<idx_t>(i)), row.end()) ==
                                      std::vector<idx_t>(upper->colidx()->data() + right[i], upper->colidx()->data() + right[i + 1]));
                }
            }
        }
    }
    return SMESH_TEST_SUCCESS;
}

/// The blocks of a mesh have the nodes of their common faces in common.
static int test_promote_blocks() {
    auto self = Communicator::self();
    for (const enum ElemType type : {TET10, TET15}) {
        auto whole  = promote_to(type, Mesh::create_tet4_cube(self, 3, 2, 2));
        auto blocks = promote_to(type, arranged(Mesh::create_tet4_cube(self, 3, 2, 2), false, true));
        SMESH_TEST_ASSERT(whole && blocks);
        SMESH_TEST_ASSERT(blocks->n_blocks() > 1);
        SMESH_TEST_EQ(blocks->n_nodes(), whole->n_nodes());
        SMESH_TEST_EQ(blocks->n_elements(), whole->n_elements());
        // Every node belongs to an element, and no two are at the same place.
        std::set<std::array<geom_t, 3>> places;
        for (size_t b = 0; b < blocks->n_blocks(); ++b) {
            auto block = blocks->block(b);
            SMESH_TEST_EQ(block->element_type(), type);
            for (int i = 0; i < block->n_nodes_per_element(); ++i) {
                for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
                    const idx_t node = block->elements()->data()[i][e];
                    const auto  x    = blocks->points()->data();
                    places.insert({x[0][node], x[1][node], x[2][node]});
                }
            }
        }
        SMESH_TEST_EQ(static_cast<ptrdiff_t>(places.size()), blocks->n_nodes());
    }
    return SMESH_TEST_SUCCESS;
}

/// A side inside the mesh has an element on both sides. A selection takes it once, from the element it has in
/// the whole mesh, also where the two are different ranks', and where a hexahedron meets two tetrahedra.
static int test_sides_inside_the_mesh_are_taken_once() {
    auto comm = Communicator::world();
    auto self = Communicator::self();
    using Source = std::pair<std::string, std::function<std::shared_ptr<Mesh>()>>;
    const std::vector<Source> cases = {{"HEX8", [&] { return Mesh::create_hex8_cube(self, 4, 4, 4); }},
                                       {"TET4", [&] { return Mesh::create_tet4_cube(self, 4, 4, 4); }},
                                       {"HEX8 + TET4", [&] { return Mesh::create_hex8_tet4_cube(self, 4, 4, 4); }}};

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 15485863;
    }
    comm->broadcast(&token, 1, 0);

    int failures = 0, id = 0;
    for (const auto &c : cases) {
        for (const bool scattered : {false, true}) {
            const Path path = make_tmp_path(("smesh_mpi_inside_" + std::to_string(id++)).c_str(), token);
            if (comm->rank() == 0) {
                std::filesystem::remove_all(path.to_string());
                SMESH_TEST_ASSERT(arranged(c.second(), scattered, false)->write(path) == SMESH_SUCCESS);
            }
            comm->barrier();
            for (const int level : {1, 2}) {
                std::shared_ptr<Mesh> meshes[2] = {Mesh::create_from_file(self, path), Mesh::create_from_file(comm, path)};
                if (level > 1) {
                    for (auto &mesh : meshes) mesh = to_semistructured(level, mesh);
                }
                for (int plane = 0; plane < 9; ++plane) {
                    std::array<double, 2> found[2];
                    for (int m = 0; m < 2; ++m) {
                        const geom_t at = static_cast<geom_t>(plane % 3 + 1) / 4;
                        WholeMesh    whole(*meshes[m]);
                        whole.sides.clear();
                        for (const auto &ss :
                             Sideset::create_from_plane(meshes[m], plane / 3 == 0, plane / 3 == 1, plane / 3 == 2, at, 1e-5)) {
                            for (ptrdiff_t i = 0; i < ss->size(); ++i) {
                                whole.add(*meshes[m], static_cast<size_t>(ss->block_id()), ss->parent()->data()[i], ss->lfi()->data()[i]);
                            }
                        }
#ifdef SMESH_ENABLE_MPI
                        if (meshes[m]->is_distributed()) whole.gather_sides(comm->get());
#endif
                        found[m] = whole.measure(whole.sides);
                    }
                    const bool ok = std::abs(found[0][0] - 1) < 1e-5 && std::abs(found[1][0] - 1) < 1e-5 &&
                                    std::abs(found[0][1] - found[1][1]) < 1e-5;
                    failures += !ok;
                    if (!ok && comm->rank() == 0) {
                        std::printf("%s%s, level %d, plane %d: area %g, moment %g; on one rank %g, %g\n",
                                    c.first.c_str(),
                                    scattered ? ", scattered" : "",
                                    level,
                                    plane,
                                    found[1][0],
                                    found[1][1],
                                    found[0][0],
                                    found[0][1]);
                    }
                }
            }
            comm->barrier();
            if (comm->rank() == 0) {
                std::filesystem::remove_all(path.to_string());
            }
        }
    }
    SMESH_TEST_EQ(failures, 0);
    return SMESH_TEST_SUCCESS;
}

/// Two pyramids on one base, whose corners they count from different ones.
static std::shared_ptr<Mesh> create_two_pyramids() {
    const geom_t x[6][3]   = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0.5, 0.5, 1}, {0.5, 0.5, -1}};
    const idx_t  pyr[2][5] = {{0, 1, 2, 3, 4}, {1, 0, 3, 2, 5}};
    auto         points    = create_host_buffer<geom_t>(3, 6);
    auto         elements  = create_host_buffer<idx_t>(5, 2);
    for (int i = 0; i < 6; ++i) {
        for (int d = 0; d < 3; ++d) points->data()[d][i] = x[i][d];
    }
    for (int e = 0; e < 2; ++e) {
        for (int k = 0; k < 5; ++k) elements->data()[k][e] = pyr[e][k];
    }
    return std::make_shared<Mesh>(Communicator::self(), PYRAMID5, elements, points);
}

/// Prisms or pyramids, and at their quadrilateral sides elements whose triangles cut them along one of the diagonals
struct CutSides {
    std::vector<std::array<geom_t, 3>> x;
    std::vector<std::array<idx_t, 6>>  wedges;
    std::vector<std::array<idx_t, 5>>  pyramids;
    std::vector<std::array<idx_t, 4>>  tets;

    /// q: the corners of the side in the order of LocalSideTable, which goes around it counterclockwise from outside
    void add_at(const idx_t *const q, const int cut, const enum ElemType type) {
        if (cut == QUAD_WHOLE) return;
        const auto a = x[q[0]], b = x[q[1]], d = x[q[3]];
        const geom_t u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v[3] = {d[0] - a[0], d[1] - a[1], d[2] - a[2]};
        const geom_t n[3]  = {(u[1] * v[2] - u[2] * v[1]) / 2, (u[2] * v[0] - u[0] * v[2]) / 2, (u[0] * v[1] - u[1] * v[0]) / 2};
        const idx_t  first = static_cast<idx_t>(x.size());
        if (type == TET4) {
            const auto c = x[q[2]];
            x.push_back({(a[0] + c[0]) / 2 + n[0], (a[1] + c[1]) / 2 + n[1], (a[2] + c[2]) / 2 + n[2]});
        } else {
            for (int k = 0; k < 4; ++k) x.push_back({x[q[k]][0] + n[0], x[q[k]][1] + n[1], x[q[k]][2] + n[2]});
        }
        for (int half = 0; half < 2; ++half) {
            const int *const t = cut_quad_triangle[cut][half];
            if (type == TET4) {
                tets.push_back({q[t[0]], q[t[1]], q[t[2]], first});
            } else if (type == WEDGE6) {
                wedges.push_back({q[t[0]], q[t[1]], q[t[2]], first + t[0], first + t[1], first + t[2]});
            } else {
                // On the base an edge of the square and its copy outside; the third corner is the apex
                const int i = t[half], j = t[half + 1], apex = t[(half + 2) % 3];
                pyramids.push_back({q[j], q[i], first + i, first + j, q[apex]});
            }
        }
    }

    /// Apart from the i others before
    static std::array<geom_t, 3> place(const int i, const geom_t dx, const geom_t dy, const geom_t dz) {
        return {static_cast<geom_t>(4 * (i % 5) - 8) + dx, static_cast<geom_t>(4 * (i / 5 % 5) - 8) + dy, static_cast<geom_t>(4 * (i / 25) - 8) + dz};
    }

    /// Prism and cuts of its three quadrilateral sides, or pyramid and cut of its base
    void add_wedge(const int i, const int cuts[3], const enum ElemType type) {
        const idx_t o = static_cast<idx_t>(x.size());
        for (int k = 0; k < 6; ++k) x.push_back(place(i, k % 3 == 1, k % 3 == 2, static_cast<geom_t>(k / 3)));
        wedges.push_back({o, o + 1, o + 2, o + 3, o + 4, o + 5});
        LocalSideTable lst;
        lst.fill(WEDGE6);
        for (int s = 0; s < 3; ++s) {
            const idx_t q[4] = {o + lst(s, 0), o + lst(s, 1), o + lst(s, 2), o + lst(s, 3)};
            add_at(q, cuts[s], type);
        }
        // With one at each triangle too: up to eight neighbours
        for (int s = 3; s < 5 && type != PYRAMID5; ++s) {
            const idx_t q[3]  = {o + lst(s, 0), o + lst(s, 1), o + lst(s, 2)};
            const idx_t first = static_cast<idx_t>(x.size());
            const auto  a     = x[q[0]];
            const auto  up    = static_cast<geom_t>(s == 3 ? -0.5 : 0.5);
            if (type == TET4) {
                x.push_back({a[0] + geom_t(0.25), a[1] + geom_t(0.25), a[2] + up});
                tets.push_back({q[0], q[1], q[2], first});
            } else {
                for (int k = 0; k < 3; ++k) x.push_back({x[q[k]][0], x[q[k]][1], x[q[k]][2] + up});
                wedges.push_back({q[0], q[1], q[2], first, first + 1, first + 2});
            }
        }
    }

    void add_pyramid(const int i, const int cut) {
        const idx_t o = static_cast<idx_t>(x.size());
        for (int k = 0; k < 4; ++k) x.push_back(place(i, k == 1 || k == 2, k > 1, 0));
        x.push_back(place(i, 0.5, 0.5, 1));
        pyramids.push_back({o, o + 1, o + 2, o + 3, o + 4});
        LocalSideTable lst;
        lst.fill(PYRAMID5);
        const idx_t q[4] = {o + lst(4, 0), o + lst(4, 1), o + lst(4, 2), o + lst(4, 3)};
        add_at(q, cut, PYRAMID5);
    }

    /// With the nodes numbered at random
    std::shared_ptr<Mesh> mesh() const {
        const size_t       n = x.size();
        std::vector<idx_t> number(n);
        for (size_t i = 0; i < n; ++i) number[i] = static_cast<idx_t>(i);
        unsigned state = 11;
        for (size_t i = n - 1; i > 0; --i) {
            state = state * 1664525u + 1013904223u;
            std::swap(number[i], number[(state >> 8) % (i + 1)]);
        }
        auto points = create_host_buffer<geom_t>(3, n);
        for (size_t i = 0; i < n; ++i) {
            for (int d = 0; d < 3; ++d) points->data()[d][number[i]] = x[i][static_cast<size_t>(d)];
        }
        std::vector<std::shared_ptr<Mesh::Block>> blocks;
        const auto                                block = [&](const char *name, const enum ElemType type, const auto &from) {
            if (from.empty()) return;
            auto elements = create_host_buffer<idx_t>(from[0].size(), from.size());
            for (size_t e = 0; e < from.size(); ++e) {
                for (size_t k = 0; k < from[e].size(); ++k) elements->data()[k][e] = number[static_cast<size_t>(from[e][k])];
            }
            blocks.push_back(std::make_shared<Mesh::Block>(name, type, elements));
        };
        block("wedges", WEDGE6, wedges);
        block("pyramids", PYRAMID5, pyramids);
        block("tets", TET4, tets);
        return std::make_shared<Mesh>(Communicator::self(), blocks, points);
    }
};

/// Prisms with every choice of whole and cut sides, or with those cut on all three so that three tetrahedra fill them
static std::shared_ptr<Mesh> create_wedges_with_cut_sides(const enum ElemType type, const bool all) {
    CutSides ret;
    for (int i = 0; i < 4 * 27; ++i) {
        const int  c[3] = {i % 3, i / 3 % 3, i / 9 % 3};
        const bool three_fill = c[0] && c[1] && c[2] && !(c[0] == c[1] && c[1] == c[2]);
        if (all || three_fill) ret.add_wedge(i, c, type);
    }
    return ret.mesh();
}

static std::shared_ptr<Mesh> create_pyramids_with_cut_sides() {
    CutSides ret;
    for (int i = 0; i < 12; ++i) ret.add_pyramid(i, i % 3);
    return ret.mesh();
}

/// Converted to tetrahedra, or refined, elements of any kind have their sides in common and fill the mesh. The
/// tetrahedra take the sidesets along.
static int test_conversion_and_refinement_conform() {
    auto comm = Communicator::world();
    auto self = Communicator::self();
    using Source = std::pair<std::string, std::function<std::shared_ptr<Mesh>()>>;
    const std::vector<Source> cases = {
            {"HEX8", [&] { return Mesh::create_hex8_cube(self, 4, 3, 3); }},
            {"WEDGE6", [&] { return extrude(create_tri3_square_3d(5, 4), 1.0, 3); }},
            {"PYRAMID5", [&] { return repeat_mesh_components(create_two_pyramids(), 9); }},
            {"HEX8 + TET4", [&] { return Mesh::create_hex8_tet4_cube(self, 4, 3, 3); }},
            {"WEDGE6 + TET4", [&] { return create_wedges_with_cut_sides(TET4, true); }},
            {"WEDGE6 + TET4, three fill", [&] { return create_wedges_with_cut_sides(TET4, false); }},
            {"WEDGE6 on WEDGE6", [&] { return create_wedges_with_cut_sides(WEDGE6, true); }},
            {"WEDGE6 on WEDGE6, three fill", [&] { return create_wedges_with_cut_sides(WEDGE6, false); }},
            {"PYRAMID5 on PYRAMID5", [&] { return create_pyramids_with_cut_sides(); }},
            {"HEX8 + WEDGE6", [&] { return Mesh::create_hex_dominant_cylinder(self, 1, 1, 1, 8, 3, 0); }},
            {"hex-dominant", [&] { return repeat_mesh_components(Mesh::create_hex_dominant_serial(self), 8); }}};

    int token = 0;
    if (comm->rank() == 0) {
        token = static_cast<int>(std::time(nullptr)) + 104729;
    }
    comm->broadcast(&token, 1, 0);

    int failures = 0, id = 0;
    for (const auto &c : cases) {
        for (const bool scattered : {false, true}) {
            const Path path = make_tmp_path(("smesh_mpi_tet4_" + std::to_string(id++)).c_str(), token);
            if (comm->rank() == 0) {
                std::filesystem::remove_all(path.to_string());
                SMESH_TEST_ASSERT(arranged(c.second(), scattered, false)->write(path) == SMESH_SUCCESS);
            }
            comm->barrier();
            auto mesh = Mesh::create_from_file(comm, path);
            SMESH_TEST_ASSERT(mesh != nullptr);
            SMESH_TEST_EQ(mesh->is_distributed(), comm->size() > 1);

            const WholeMesh before(*mesh);
            const auto      skin_before = before.measure(before.open_sides());
            const auto      as_before   = [&](const std::array<double, 2> &skin) {
                return std::abs(skin[0] - skin_before[0]) < 1e-5 * skin_before[0] && std::abs(skin[1] - skin_before[1]) < 1e-5 * skin_before[1];
            };
            for (const int level : {2, 3}) {
                auto fine = level == 2 ? refine(mesh, 1) : ss_to_linear(to_semistructured(level, mesh));
                SMESH_TEST_ASSERT(fine != nullptr);
                const WholeMesh whole(*fine);
                const auto      skin = whole.measure(whole.open_sides());
                failures += !as_before(skin);
                if (!as_before(skin) && comm->rank() == 0) {
                    std::printf("%s%s, refined at level %d: area %g of %g, volume %g of %g\n",
                                c.first.c_str(),
                                scattered ? ", scattered" : "",
                                level,
                                skin[0],
                                skin_before[0],
                                skin[1],
                                skin_before[1]);
                }
            }

            int n_skins = 0;
            for (auto &skin : skin_sidesets(mesh)) {
                mesh->add_sideset("skin" + std::to_string(n_skins++), skin);
            }
            auto tets = convert_to(TET4, mesh);
            SMESH_TEST_ASSERT(tets != nullptr);
            SMESH_TEST_EQ(static_cast<int>(tets->sidesets().size()), n_skins);
            double inverted = 0;
            for (size_t b = 0; b < tets->n_blocks(); ++b) {
                SMESH_TEST_EQ(tets->element_type(static_cast<block_idx_t>(b)), TET4);
                const auto t = tets->block(b)->elements()->data();
                const auto x = tets->points()->data();
                for (ptrdiff_t e = 0; e < tets->block(b)->n_elements(); ++e) {
                    double j[3][3];
                    for (int k = 0; k < 3; ++k) {
                        for (int d = 0; d < 3; ++d) j[k][d] = (double)x[d][t[k + 1][e]] - (double)x[d][t[0][e]];
                    }
                    inverted += j[0][0] * (j[1][1] * j[2][2] - j[1][2] * j[2][1]) - j[0][1] * (j[1][0] * j[2][2] - j[1][2] * j[2][0]) +
                                        j[0][2] * (j[1][0] * j[2][1] - j[1][1] * j[2][0]) <= 0;
                }
            }

            const WholeMesh after(*tets);
            if (mesh->element_type(0) == WEDGE6 && c.first.find("three fill") != std::string::npos) {
                SMESH_TEST_EQ(tets->n_elements(0), 3 * mesh->n_elements(0));
            }
            const auto      open_after  = after.open_sides();
            const auto      skin_after  = after.measure(open_after);
            WholeMesh       along       = after;
            along.sides.clear();
            for (const auto &named : tets->sidesets()) {
                const auto &ss = named.second;
                for (ptrdiff_t i = 0; i < ss->size(); ++i) {
                    along.add(*tets, static_cast<size_t>(ss->block_id()), ss->parent()->data()[i], ss->lfi()->data()[i]);
                }
            }
#ifdef SMESH_ENABLE_MPI
            if (tets->is_distributed()) along.gather_sides(comm->get());
#endif
            std::set<SideGids> open, taken;
            for (const auto &side : open_after) open.insert(sorted(side));
            for (const auto &side : along.sides) taken.insert(sorted(side));

            const bool ok = inverted == 0 && as_before(skin_after) && open == taken && along.sides.size() == taken.size();
            failures += !ok;
            if (!ok && comm->rank() == 0) {
                std::printf("%s%s to TET4: area %g of %g, volume %g of %g, %g inverted, %ld sides in the sidesets of %ld\n",
                            c.first.c_str(),
                            scattered ? ", scattered" : "",
                            skin_after[0],
                            skin_before[0],
                            skin_after[1],
                            skin_before[1],
                            inverted,
                            static_cast<long>(along.sides.size()),
                            static_cast<long>(open.size()));
            }
            comm->barrier();
            if (comm->rank() == 0) {
                std::filesystem::remove_all(path.to_string());
            }
        }
    }
    SMESH_TEST_EQ(failures, 0);
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char **argv) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_serial_trishell3_refine);
    SMESH_RUN_TEST(test_refine_level_one_types);
    SMESH_RUN_TEST(test_promote_blocks);
    SMESH_RUN_TEST(test_graph_of_refined_meshes);
    SMESH_RUN_TEST(test_conversion_and_refinement_conform);
    SMESH_RUN_TEST(test_sides_inside_the_mesh_are_taken_once);
    SMESH_RUN_TEST(test_mpi_hex8_refine);
    SMESH_RUN_TEST(test_mpi_tet4_refine);
    SMESH_RUN_TEST(test_mpi_tri3_refine);
    SMESH_RUN_TEST(test_mpi_trishell3_refine);
    SMESH_RUN_TEST(test_mpi_edge2_refine);
    SMESH_RUN_TEST(test_mpi_quad4_refine);
    SMESH_RUN_TEST(test_mpi_wedge6_refine);
    SMESH_RUN_TEST(test_mpi_hex_wedge_refine);
    SMESH_RUN_TEST(test_mpi_pyramid_refine);
    SMESH_RUN_TEST(test_mpi_hex_dominant_refine);
    SMESH_RUN_TEST(test_mpi_higher_order_ss_refine_rejected);
    SMESH_RUN_TEST(test_mpi_promote_tet10);
    SMESH_RUN_TEST(test_mpi_promote_tet15);
    SMESH_RUN_TEST(test_mpi_promote_tri6);
    SMESH_RUN_TEST(test_mpi_promote_trishell6);
    SMESH_RUN_TEST(test_mpi_promote_quad9);
    SMESH_RUN_TEST(test_mpi_promote_quadshell9);
    SMESH_RUN_TEST(test_mpi_promote_hex27);
    SMESH_RUN_TEST(test_mpi_hex_promote_refine_nodeset);
    SMESH_RUN_TEST(test_mpi_promote_tet10_multiblock);
    SMESH_RUN_TEST(test_mpi_quad_extrude);
    SMESH_RUN_TEST(test_mpi_clone_convert);
    SMESH_RUN_TEST(test_mpi_ss_derefine);
    SMESH_RUN_TEST(test_mpi_mesh_sideset_io);
    SMESH_RUN_TEST(test_mpi_mesh_edgeset_nodeset_io);
    SMESH_RUN_TEST(test_mpi_write_with_xdmf);
    SMESH_RUN_TEST(test_mpi_owned_nodes_are_complete);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}

