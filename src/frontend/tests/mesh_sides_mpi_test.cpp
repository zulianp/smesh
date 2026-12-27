#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <vector>

#include "smesh_adjacency.hpp"
#include "smesh_edgeset.hpp"
#include "smesh_mesh.hpp"
#include "smesh_nodeset.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_sideset.hpp"
#include "smesh_test.hpp"

using namespace smesh;

using Vec3 = std::array<double, 3>;

/// The corners of a block's elements, those of the macro elements where it is semi-structured
struct Corners {
    enum ElemType  family;
    LocalSideTable sides;
    int            at[8] = {0, 1, 2, 3, 4, 5, 6, 7};
    idx_t        **elements;
    geom_t       **points;

    Corners(const Mesh &mesh, const block_idx_t b) : family(mesh.element_type(b)) {
        elements = mesh.elements(b)->data();
        points   = mesh.points()->data();
        if (is_semistructured_type(family)) {
            const int level = semistructured_level(family);
            int       n     = 0;
            family          = ss_source_family(family);
            ss_source_family_corners(family, level, at, &n);
        }
        sides.fill(family);
    }

    int n_sides() const { return elem_num_sides(family); }

    /// The side's normal times its area; adds a third of the flux of x through it to `volume`
    Vec3 normal(const ptrdiff_t e, const int s, double &volume) const {
        const int nn = elem_num_nodes(side_type(family, s));
        Vec3      x[4];
        for (int i = 0; i < nn; ++i) {
            for (int d = 0; d < 3; ++d) {
                x[i][d] = points[d][elements[at[sides(s, i)]][e]];
            }
        }
        Vec3 n = {0, 0, 0};
        for (int t = 2; t < nn; ++t) {
            for (int d = 0; d < 3; ++d) {
                const int    a = (d + 1) % 3, b = (d + 2) % 3;
                const double nd = ((x[t - 1][a] - x[0][a]) * (x[t][b] - x[0][b]) - (x[t - 1][b] - x[0][b]) * (x[t][a] - x[0][a])) / 2;
                n[d] += nd;
                volume += x[0][d] * nd / 3;
            }
        }
        return n;
    }
};

static double length(const Vec3 &n) { return std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]); }

/// Every element's sides are closed, with their normals outwards; the skin is that of the box [0,1]x[0,2]x[0,3]
/// and nothing inside it, whatever the blocks.
static int check_sides_and_skin(const std::shared_ptr<Mesh> &mesh, const bool is_box) {
    SMESH_TEST_ASSERT(mesh != nullptr);
    double volume = 0;
    for (size_t b = 0; b < mesh->n_blocks(); ++b) {
        const Corners corners(*mesh, static_cast<block_idx_t>(b));
        const ptrdiff_t n_owned = mesh->is_distributed() ? mesh->block(b)->n_elements_owned() : mesh->n_elements(static_cast<block_idx_t>(b));
        for (ptrdiff_t e = 0; e < n_owned; ++e) {
            double element_volume = 0;
            Vec3   sum            = {0, 0, 0};
            for (int s = 0; s < corners.n_sides(); ++s) {
                const Vec3 n = corners.normal(e, s, element_volume);
                for (int d = 0; d < 3; ++d) {
                    sum[d] += n[d];
                }
            }
            SMESH_TEST_ASSERT(length(sum) < 1e-6);
            SMESH_TEST_ASSERT(element_volume > 0);
            volume += element_volume;
        }
    }

    // Of the skin: its area, the flux of x / 3 and the sum of the normals; of the elements: the volume
    double area = 0, skin_volume = 0;
    Vec3   sum = {0, 0, 0};
    for (const auto &skin : skin_sidesets(mesh)) {
        const Corners corners(*mesh, skin->block_id());
        for (ptrdiff_t i = 0; i < skin->size(); ++i) {
            const Vec3 n = corners.normal(skin->parent()->data()[i], skin->lfi()->data()[i], skin_volume);
            area += length(n);
            for (int d = 0; d < 3; ++d) {
                sum[d] += n[d];
            }
        }
    }
    double all[6] = {area, skin_volume, volume, sum[0], sum[1], sum[2]};
    mesh->comm()->sum(all, 6, SMESH_FLOAT64);
    area        = all[0];
    skin_volume = all[1];
    volume      = all[2];
    SMESH_TEST_ASSERT(length({all[3], all[4], all[5]}) < 1e-5);
    SMESH_TEST_ASSERT(std::abs(skin_volume - volume) < 1e-5);
    if (is_box) {
        SMESH_TEST_ASSERT(std::abs(volume - 6) < 1e-5);
        SMESH_TEST_ASSERT(std::abs(area - 22) < 1e-5);
    }
    return SMESH_TEST_SUCCESS;
}

static int test_sides_and_skin() {
    auto       comm = Communicator::world();
    const auto quad = Mesh::create_square(comm, QUAD4, 3, 3, 0, 0, 1, 2);
    // Prisms on triangles, with triangles at the bottom and at the top
    const auto wedges = extrude(convert_to(TRI3, quad), 3, 4);
    SMESH_TEST_EQ(wedges->element_type(0), WEDGE6);

    const std::shared_ptr<Mesh> boxes[] = {Mesh::create_hex8_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3),
                                           Mesh::create_tet4_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3),
                                           Mesh::create_hex8_checkerboard_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3),
                                           Mesh::create_hex8_bidomain_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3),
                                           Mesh::create_hex8_tet4_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3),
                                           wedges};
    for (const auto &box : boxes) {
        SMESH_TEST_EQ(check_sides_and_skin(box, true), SMESH_TEST_SUCCESS);
        for (const int level : {2, 4}) {
            SMESH_TEST_EQ(check_sides_and_skin(to_semistructured(level, box), true), SMESH_TEST_SUCCESS);
        }
    }

    // A hexahedron, a wedge, a pyramid and a tetrahedron
    const auto hex_dominant = Mesh::create_hex_dominant_serial(Communicator::self());
    SMESH_TEST_EQ(check_sides_and_skin(hex_dominant, false), SMESH_TEST_SUCCESS);
    SMESH_TEST_EQ(check_sides_and_skin(to_semistructured(2, hex_dominant), false), SMESH_TEST_SUCCESS);

    // Their skin has triangles and quadrilaterals: no mesh of one type
    SMESH_TEST_ASSERT(skin(wedges) == nullptr);
    return SMESH_TEST_SUCCESS;
}

/// The area of the elements that the ranks own, of triangles and quadrilaterals, by their corners
static double area_of(const Mesh &mesh) {
    double area = 0;
    for (size_t b = 0; b < mesh.n_blocks(); ++b) {
        const auto      block   = mesh.block(b);
        const ptrdiff_t n_owned = mesh.is_distributed() ? block->n_elements_owned() : block->n_elements();
        const int       nn      = block->n_nodes_per_element() == 3 ? 3 : 4;
        for (ptrdiff_t e = 0; e < n_owned; ++e) {
            for (int t = 2; t < nn; ++t) {
                Vec3 u, v;
                for (int d = 0; d < 3; ++d) {
                    const geom_t *const x = mesh.points()->data()[d];
                    u[d] = x[block->elements()->data()[t - 1][e]] - x[block->elements()->data()[0][e]];
                    v[d] = x[block->elements()->data()[t][e]] - x[block->elements()->data()[0][e]];
                }
                area += length({u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]}) / 2;
            }
        }
    }
    mesh.comm()->sum(&area, 1, SMESH_FLOAT64);
    return area;
}

/// Surfaces as meshes, also where a rank has no side and does not know the sides' type
static int test_mesh_from_sideset() {
    auto       comm    = Communicator::world();
    const auto wedges  = extrude(convert_to(TRI3, Mesh::create_square(comm, QUAD4, 4, 3, 0, 0, 1, 2)), 3, 4);
    const auto on_side = [](const geom_t x, const geom_t, const geom_t) { return std::abs(x) < 1e-6; };
    const auto on_top  = [](const geom_t, const geom_t, const geom_t z) { return std::abs(z - 3) < 1e-5; };
    for (const auto &mesh : {wedges, to_semistructured(2, wedges)}) {
        auto side = mesh_from_sideset(mesh, Sideset::create_from_selector(mesh, on_side)[0]);
        SMESH_TEST_ASSERT(side != nullptr);
        SMESH_TEST_ASSERT(std::abs(area_of(*(mesh == wedges ? side : ssquad_to_quad4(side))) - 6) < 1e-5);
    }
    auto top = mesh_from_sideset(wedges, Sideset::create_from_selector(wedges, on_top)[0]);
    SMESH_TEST_ASSERT(top != nullptr);
    SMESH_TEST_ASSERT(std::abs(area_of(*top) - 2) < 1e-5);

    for (const auto &box : {Mesh::create_hex8_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3), Mesh::create_tet4_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3)}) {
        auto surface = skin(box);
        SMESH_TEST_ASSERT(surface != nullptr);
        SMESH_TEST_ASSERT(std::abs(area_of(*surface) - 22) < 1e-5);
        SMESH_TEST_ASSERT(std::abs(area_of(*refine(surface, 1)) - 22) < 1e-5);
        if (surface->is_distributed()) {
            const auto block = surface->block(0);
            SMESH_TEST_EQ(comm->sum(block->n_elements_owned()), surface->distributed()->n_elements_global());
            // Before the shared elements there are only nodes of this rank
            for (ptrdiff_t e = 0; e < block->n_elements_owned_not_shared(); ++e) {
                for (int d = 0; d < block->n_nodes_per_element(); ++d) {
                    SMESH_TEST_ASSERT(block->elements()->data()[d][e] < surface->distributed()->n_nodes_owned());
                }
            }
        }
    }
    return SMESH_TEST_SUCCESS;
}

/// refine() carries a side of the box, the edges and the nodes of one of its edges, and the geometry
static int check_sets_through_refine(const std::shared_ptr<Mesh> &mesh, const geom_t area) {
    const auto on_side = [](const geom_t x, const geom_t, const geom_t) { return std::abs(x) < 1e-6; };
    const auto on_edge = [](const Mesh &m, const idx_t i) {
        return std::abs(m.points()->data()[0][i]) < 1e-6 && std::abs(m.points()->data()[1][i]) < 1e-6;
    };
    mesh->add_sidesets("side", Sideset::create_from_selector(mesh, on_side));

    std::vector<idx_t> nodes;
    for (ptrdiff_t i = 0; i < mesh->n_nodes(); ++i) {
        if (on_edge(*mesh, static_cast<idx_t>(i))) nodes.push_back(static_cast<idx_t>(i));
    }
    auto node_buffer = create_host_buffer<idx_t>(nodes.size());
    std::copy(nodes.begin(), nodes.end(), node_buffer->data());
    mesh->add_nodeset("edge", Nodeset::create(mesh->comm(), node_buffer, mesh->is_distributed() ? mesh->distributed()->node_mapping() : nullptr));

    // One entry for each element at the edge: of the elements' own, not of the mesh
    const auto edge_length = [&](const Mesh &m, const Edgeset &set, double &length) {
        LocalEdgeTable edges;
        edges.fill(m.element_type(set.block_id()));
        const auto elements = m.elements(set.block_id())->data();
        for (ptrdiff_t i = 0; i < set.size(); ++i) {
            const idx_t a = elements[edges(set.lei()->data()[i], 0)][set.parent()->data()[i]];
            const idx_t b = elements[edges(set.lei()->data()[i], 1)][set.parent()->data()[i]];
            SMESH_TEST_ASSERT(on_edge(m, a) && on_edge(m, b));
            length += std::abs(m.points()->data()[2][a] - m.points()->data()[2][b]);
        }
        return SMESH_TEST_SUCCESS;
    };
    double coarse_length = 0;
    for (size_t b = 0; b < mesh->n_blocks(); ++b) {
        const auto          block = mesh->block(b);
        const enum ElemType type  = block->element_type();
        if (type == PYRAMID5) continue;
        LocalEdgeTable edges;
        edges.fill(type);
        std::vector<std::pair<element_idx_t, i16>> found;
        for (ptrdiff_t e = 0; e < block->n_elements(); ++e) {
            for (int d = 0; d < elem_num_edges(type); ++d) {
                if (on_edge(*mesh, block->elements()->data()[edges(d, 0)][e]) && on_edge(*mesh, block->elements()->data()[edges(d, 1)][e])) {
                    found.push_back({static_cast<element_idx_t>(e), static_cast<i16>(d)});
                }
            }
        }
        auto parent = create_host_buffer<element_idx_t>(found.size());
        auto lei    = create_host_buffer<i16>(found.size());
        for (size_t i = 0; i < found.size(); ++i) {
            parent->data()[i] = found[i].first;
            lei->data()[i]    = found[i].second;
        }
        mesh->add_edgeset("edges", Edgeset::create(mesh->comm(), parent, lei, static_cast<block_idx_t>(b), block->element_mapping()));
        SMESH_TEST_EQ(edge_length(*mesh, *mesh->edgesets("edges").back(), coarse_length), SMESH_TEST_SUCCESS);
    }

    for (const int levels : {1, 2}) {
        auto fine = refine(mesh, levels);
        SMESH_TEST_ASSERT(fine != nullptr);

        double all[4] = {0, 0, 0, 0}, volume = 0;
        for (const auto &side : fine->sidesets("side")) {
            const Corners corners(*fine, side->block_id());
            for (ptrdiff_t i = 0; i < side->size(); ++i) {
                const Vec3 n = corners.normal(side->parent()->data()[i], side->lfi()->data()[i], volume);
                all[0] += length(n);
                for (int d = 0; d < 3; ++d) all[1 + d] += n[d];
            }
        }
        mesh->comm()->sum(all, 4, SMESH_FLOAT64);
        SMESH_TEST_ASSERT(std::abs(all[0] - area) < 1e-5);
        SMESH_TEST_ASSERT(std::abs(all[1] + area) < 1e-5 && std::abs(all[2]) < 1e-5 && std::abs(all[3]) < 1e-5);

        double fine_length = 0;
        for (const auto &edges : fine->edgesets("edges")) {
            SMESH_TEST_EQ(edge_length(*fine, *edges, fine_length), SMESH_TEST_SUCCESS);
        }
        SMESH_TEST_ASSERT(std::abs(fine_length - coarse_length) < 1e-5);

        // All the nodes there, and no others
        std::vector<char> in_set(static_cast<size_t>(fine->n_nodes()), 0);
        const auto        set = fine->nodesets("edge")[0];
        for (ptrdiff_t i = 0; i < set->size(); ++i) {
            in_set[set->nodes()->data()[i]] = 1;
        }
        for (ptrdiff_t i = 0; i < fine->n_nodes(); ++i) {
            SMESH_TEST_EQ(static_cast<int>(in_set[i]), static_cast<int>(on_edge(*fine, static_cast<idx_t>(i))));
        }

        if (fine->n_blocks() == mesh->n_blocks()) {
            for (size_t b = 0; b < mesh->n_blocks(); ++b) {
                SMESH_TEST_EQ(fine->geom_map(b), geom_map_inherit(mesh->geom_map(b), fine->element_type(b)));
            }
        }
    }
    return SMESH_TEST_SUCCESS;
}

static int test_sets_through_refine() {
    auto comm = Communicator::world();
    for (const auto &box : {Mesh::create_hex8_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3),
                            Mesh::create_tet4_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3),
                            Mesh::create_hex8_checkerboard_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3),
                            Mesh::create_hex8_bidomain_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3),
                            Mesh::create_hex8_tet4_cube(comm, 4, 2, 4, 0, 0, 0, 1, 2, 3),
                            extrude(convert_to(TRI3, Mesh::create_square(comm, QUAD4, 4, 3, 0, 0, 1, 2)), 3, 4)}) {
        SMESH_TEST_EQ(check_sets_through_refine(box, 6), SMESH_TEST_SUCCESS);
    }

    // A pyramid, a hexahedron on its base and a tetrahedron, whose block is not the second of the refined mesh
    auto             points = create_host_buffer<geom_t>(3, 10);
    static const int at[10][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {0, 0, -1}, {1, 0, -1}, {1, 1, -1}, {0, 1, -1}, {-1, 1, 1}};
    for (int i = 0; i < 10; ++i) {
        for (int d = 0; d < 3; ++d) points->data()[d][i] = static_cast<geom_t>(at[i][d]);
    }
    const auto block = [](const char *name, const enum ElemType type, const std::vector<idx_t> &nodes) {
        auto elements = create_host_buffer<idx_t>(nodes.size(), 1);
        for (size_t i = 0; i < nodes.size(); ++i) elements->data()[i][0] = nodes[i];
        return std::make_shared<Mesh::Block>(name, type, elements);
    };
    auto mesh = std::make_shared<Mesh>(Communicator::self(),
                                       std::vector<std::shared_ptr<Mesh::Block>>{block("pyramid", PYRAMID5, {0, 1, 2, 3, 4}),
                                                                                 block("tet", TET4, {3, 0, 4, 9}),
                                                                                 block("hex", HEX8, {5, 6, 7, 8, 0, 1, 2, 3})},
                                       points);
    auto sides = Sideset::create_from_selector(mesh, [](const geom_t, const geom_t, const geom_t z) { return std::abs(z + 1) < 1e-6; });
    mesh->add_sidesets("bottom", sides);
    auto tet_side = Sideset::create_from_selector(mesh, [](const geom_t x, const geom_t, const geom_t) { return x < -0.3; }, {"tet"});
    mesh->add_sidesets("tet", tet_side);
    for (const int levels : {1, 2}) {
        auto fine = refine(mesh, levels);
        SMESH_TEST_ASSERT(fine != nullptr);
        SMESH_TEST_EQ(fine->n_blocks(), size_t(4));
        for (const char *const name : {"bottom", "tet"}) {
            double area[2] = {0, 0}, volume = 0;
            for (int k = 0; k < 2; ++k) {
                const auto &m = k ? fine : mesh;
                Vec3        n = {0, 0, 0};
                for (const auto &side : m->sidesets(name)) {
                    const Corners corners(*m, side->block_id());
                    for (ptrdiff_t i = 0; i < side->size(); ++i) {
                        const Vec3 own = corners.normal(side->parent()->data()[i], side->lfi()->data()[i], volume);
                        for (int d = 0; d < 3; ++d) n[d] += own[d];
                    }
                }
                area[k] = length(n);
            }
            SMESH_TEST_ASSERT(area[0] > 0.1);
            SMESH_TEST_ASSERT(std::abs(area[0] - area[1]) < 1e-5);
        }
    }
    return SMESH_TEST_SUCCESS;
}

/// A rank without sides of the sideset, or with one kind of them, does not hold up the others.
static int test_surfaces_on_some_ranks() {
    auto       world  = Communicator::world();
    auto       wedges = extrude(Mesh::create_tri3_square(world, 6, 6), 1, 2);
    const auto on     = [&](const std::function<bool(geom_t, geom_t, geom_t)> &select) {
        long long area[2] = {0, 0};
        for (const auto &surface : create_surfaces_from_sidesets(wedges, Sideset::create_from_selector(wedges, select))) {
            area[surface.first == TRISHELL3 ? 0 : 1] += static_cast<long long>(surface.second->extent(1));
        }
        wedges->comm()->sum(area, 2, SMESH_INT64);
        return std::make_pair(area[0], area[1]);
    };
    const geom_t eps = 1e-5;
    // The owned and the copied ones: at least those of the whole mesh
    const auto front = on([&](geom_t, const geom_t y, geom_t) { return y < eps; });
    const auto both  = on([&](geom_t, const geom_t y, const geom_t z) { return y < eps || z < eps; });
    SMESH_TEST_EQ(front.first, 0LL);
    SMESH_TEST_ASSERT(front.second >= 12);
    SMESH_TEST_ASSERT(both.first >= 72);
    SMESH_TEST_EQ(both.second, front.second);
    return SMESH_TEST_SUCCESS;
}

/// The neighbours and the graph are those of the blocks the mesh has now.
static int test_tables_follow_the_blocks() {
    auto       self  = Communicator::self();
    const auto fresh = [](const Mesh &mesh) {
        return std::make_shared<Mesh>(mesh.comm(), std::vector<std::shared_ptr<Mesh::Block>>(mesh.blocks()), mesh.points());
    };
    const auto same = [&](Mesh &mesh) {
        auto       expected = fresh(mesh);
        const auto equal    = [](const auto &a, const auto &b) {
            return a && b && a->size() == b->size() && std::equal(a->data(), a->data() + a->size(), b->data());
        };
        bool ok = equal(mesh.node_to_node_graph()->colidx(), expected->node_to_node_graph()->colidx()) &&
                  equal(mesh.node_to_node_graph_upper_triangular()->colidx(), expected->node_to_node_graph_upper_triangular()->colidx()) &&
                  equal(mesh.node_to_element_graph()->colidx(), expected->node_to_element_graph()->colidx());
        for (size_t b = 0; b < mesh.n_blocks(); ++b) {
            ok = ok && equal(mesh.half_face_table(static_cast<block_idx_t>(b)), expected->half_face_table(static_cast<block_idx_t>(b)));
        }
        return ok;
    };
    auto part = create_host_buffer<element_idx_t>(7);
    for (ptrdiff_t i = 0; i < 7; ++i) part->data()[i] = static_cast<element_idx_t>(3 * i + 1);

    auto mesh = Mesh::create_hex8_cube(self, 4, 3, 3);
    SMESH_TEST_ASSERT(same(*mesh));
    SMESH_TEST_EQ(mesh->split_block(part, "part", 0), SMESH_SUCCESS);
    SMESH_TEST_EQ(mesh->n_blocks(), size_t(2));
    SMESH_TEST_ASSERT(same(*mesh));
    auto removed = mesh->block(1);
    mesh->remove_block(1);
    SMESH_TEST_ASSERT(same(*mesh));
    mesh->add_block(removed);
    SMESH_TEST_ASSERT(same(*mesh));
    mesh->add_block("again", HEX8, removed->elements());
    SMESH_TEST_EQ(mesh->n_blocks(), size_t(3));
    SMESH_TEST_ASSERT(mesh->half_face_table(2) != nullptr);

    auto layer = Mesh::create_hex8_cube(self, 4, 4, 4);
    SMESH_TEST_EQ(layer->split_boundary_layer(), SMESH_SUCCESS);
    SMESH_TEST_ASSERT(same(*layer));

    // Of an odd number of cells one half is larger
    auto halves = Mesh::create_hex8_bidomain_cube(self, 3, 3, 3);
    SMESH_TEST_EQ(halves->n_elements(0), ptrdiff_t(9));
    SMESH_TEST_EQ(halves->n_elements(1), ptrdiff_t(18));
    SMESH_TEST_ASSERT(same(*halves));
    return SMESH_TEST_SUCCESS;
}

static int test_surface_is_closed() {
    auto comm    = Communicator::self();
    auto surface = skin(Mesh::create_tet4_cube(comm, 3, 3, 3));
    SMESH_TEST_ASSERT(surface_is_closed(surface));
    SMESH_TEST_ASSERT(surface_is_closed(skin(Mesh::create_hex8_cube(comm, 3, 3, 3))));
    SMESH_TEST_ASSERT(surface_is_closed(skin(promote_to(HEX27, Mesh::create_hex8_cube(comm, 3, 3, 3)))));

    // The faces of refined tetrahedra at level 2 are those of the promoted ones
    auto       second = skin(promote_to(TET10, Mesh::create_tet4_cube(comm, 3, 3, 3)));
    auto       fine   = skin(to_semistructured(2, Mesh::create_tet4_cube(comm, 3, 3, 3)));
    const auto places = [](const Mesh &mesh) {
        std::vector<geom_t> ret;
        for (ptrdiff_t e = 0; e < mesh.n_elements(0); ++e) {
            for (int i = 0; i < 6; ++i) {
                for (int d = 0; d < 3; ++d) ret.push_back(mesh.points()->data()[d][mesh.elements(0)->data()[i][e]]);
            }
        }
        return ret;
    };
    SMESH_TEST_ASSERT(second && fine);
    SMESH_TEST_EQ(second->element_type(0), TRISHELL6);
    SMESH_TEST_EQ(fine->element_type(0), TRISHELL6);
    SMESH_TEST_ASSERT(surface_is_closed(second) && surface_is_closed(fine));
    SMESH_TEST_ASSERT(places(*second) == places(*fine));
    // Without a type above
    SMESH_TEST_ASSERT(!skin(to_semistructured(3, Mesh::create_tet4_cube(comm, 2, 2, 2))));

    auto open = create_host_buffer<idx_t>(3, surface->n_elements() - 1);
    for (int d = 0; d < 3; ++d) {
        std::copy_n(surface->elements(0)->data()[d], surface->n_elements() - 1, open->data()[d]);
    }
    SMESH_TEST_ASSERT(!surface_is_closed(std::make_shared<Mesh>(comm, surface->element_type(0), open, surface->points())));
    return SMESH_TEST_SUCCESS;
}

static int test_bounding_box() {
    // A ball, whose extreme points are few: threads that share a minimum lose them
    auto mesh = Mesh::create_hex8_cube(Communicator::self(), 48, 48, 48, -1, -1, -1, 1, 1, 1);
    auto x    = mesh->points()->data();
    for (ptrdiff_t i = 0; i < mesh->n_nodes(); ++i) {
        const double r = std::sqrt(double(x[0][i]) * x[0][i] + double(x[1][i]) * x[1][i] + double(x[2][i]) * x[2][i]);
        const double m = std::max({std::abs(x[0][i]), std::abs(x[1][i]), std::abs(x[2][i])});
        for (int d = 0; d < 3; ++d) {
            x[d][i] = r > 0 ? static_cast<geom_t>(x[d][i] * m / r) : 0;
        }
    }
    for (int repeat = 0; repeat < 50; ++repeat) {
        auto box = mesh->compute_bounding_box();
        for (int d = 0; d < 3; ++d) {
            SMESH_TEST_EQ(box.first->data()[d], *std::min_element(x[d], x[d] + mesh->n_nodes()));
            SMESH_TEST_EQ(box.second->data()[d], *std::max_element(x[d], x[d] + mesh->n_nodes()));
        }
    }
    return SMESH_TEST_SUCCESS;
}

/// Every edge once, from its lower node, in one block or in two
static int test_edge_graph() {
    auto            comm = Communicator::self();
    const ptrdiff_t nx = 3, ny = 4, nz = 2;
    const ptrdiff_t n_square = nx * (ny + 1) + (nx + 1) * ny;
    const ptrdiff_t n_cube   = n_square * (nz + 1) + (nx + 1) * (ny + 1) * nz;

    const std::pair<std::shared_ptr<Mesh>, ptrdiff_t> meshes[] = {{Mesh::create_square(comm, QUAD4, nx, ny), n_square},
                                                                  {Mesh::create_hex8_cube(comm, nx, ny, nz), n_cube}};
    for (const auto &m : meshes) {
        auto two_blocks = m.first->clone();
        auto part       = create_host_buffer<element_idx_t>(two_blocks->n_elements() / 2);
        for (size_t i = 0; i < part->size(); ++i) {
            part->data()[i] = static_cast<element_idx_t>(2 * i);
        }
        SMESH_TEST_EQ(two_blocks->split_block(part, "part", 0), SMESH_SUCCESS);
        for (const auto &mesh : {m.first, two_blocks}) {
            auto edges = mesh->edge_graph();
            SMESH_TEST_EQ(edges->nnz(), m.second);
            for (ptrdiff_t i = 0; i < mesh->n_nodes(); ++i) {
                for (count_t k = edges->rowptr()->data()[i]; k < edges->rowptr()->data()[i + 1]; ++k) {
                    SMESH_TEST_ASSERT(edges->colidx()->data()[k] > i);
                }
            }
        }
    }
    return SMESH_TEST_SUCCESS;
}

static int test_promotion_uses_every_node() {
    auto                    quad9 = promote_to(QUAD9, Mesh::create_square(Communicator::self(), QUAD4, 3, 4));
    std::vector<char>       used(static_cast<size_t>(quad9->n_nodes()), 0);
    for (int d = 0; d < 9; ++d) {
        for (ptrdiff_t e = 0; e < quad9->n_elements(); ++e) {
            used[quad9->elements(0)->data()[d][e]] = 1;
        }
    }
    SMESH_TEST_EQ(quad9->n_nodes(), ptrdiff_t((2 * 3 + 1) * (2 * 4 + 1)));
    SMESH_TEST_EQ(std::count(used.begin(), used.end(), 1), quad9->n_nodes());
    return SMESH_TEST_SUCCESS;
}

int main(int argc, char *argv[]) {
    SMESH_UNIT_TEST_INIT(argc, argv);
    SMESH_RUN_TEST(test_sides_and_skin);
    SMESH_RUN_TEST(test_mesh_from_sideset);
    SMESH_RUN_TEST(test_sets_through_refine);
    SMESH_RUN_TEST(test_surfaces_on_some_ranks);
    SMESH_RUN_TEST(test_tables_follow_the_blocks);
    SMESH_RUN_TEST(test_surface_is_closed);
    SMESH_RUN_TEST(test_bounding_box);
    SMESH_RUN_TEST(test_edge_graph);
    SMESH_RUN_TEST(test_promotion_uses_every_node);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
