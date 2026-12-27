#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <vector>

#include "smesh_adjacency.hpp"
#include "smesh_mesh.hpp"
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
    const auto quad = Mesh::create_square(comm, QUAD4, 2, 3, 0, 0, 1, 2);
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
    if (comm->size() == 1) {
        SMESH_TEST_ASSERT(skin(wedges) == nullptr);
    }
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
    SMESH_RUN_TEST(test_surface_is_closed);
    SMESH_RUN_TEST(test_bounding_box);
    SMESH_RUN_TEST(test_edge_graph);
    SMESH_RUN_TEST(test_promotion_uses_every_node);
    SMESH_UNIT_TEST_FINALIZE();
    return SMESH_UNIT_TEST_ERR();
}
