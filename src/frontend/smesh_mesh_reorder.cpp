#include "smesh_mesh_reorder.hpp"

#include "smesh_env.hpp"
#include "smesh_mesh.hpp"
#include "smesh_ops.hpp"
#include "smesh_reorder.hpp"
#include "smesh_semistructured.hpp"
#include "smesh_sfc.hpp"
#include "smesh_sideset.hpp"
#include "smesh_edgeset.hpp"
#include "smesh_sort.hpp"
#include "smesh_tracer.hpp"

#ifdef SMESH_ENABLE_MPI
#include "smesh_distributed_base.hpp"
#endif

#include <algorithm>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <vector>

namespace smesh {

class SFC::Impl {
public:
  std::string ordering_type;
};

SFC::SFC(const std::string &ordering_type) : impl_(std::make_unique<Impl>()) {
  impl_->ordering_type = ordering_type;
}
SFC::SFC() : impl_(std::make_unique<Impl>()) {
  impl_->ordering_type = "morton3";
}
SFC::~SFC() = default;

std::shared_ptr<SFC> SFC::create_from_env() {
  auto ret = std::make_shared<SFC>();
  ret->impl_->ordering_type =
      Env::read_string("SMESH_ORDERING_TYPE", ret->impl_->ordering_type);
  return ret;
}

namespace {

// The numbering in which the elements first use the nodes, the elements taken along the curve:
// order[i] is the i-th one, counted over the blocks as they were before the reordering, which kept
// the order within each block. Nodes of no element come last.
SharedBuffer<idx_t> number_nodes_by_first_use(
    const Mesh &mesh, const ptrdiff_t n_total, const idx_t *const order,
    const block_idx_t *const element_block) {
  const ptrdiff_t n_nodes = mesh.n_nodes();
  auto scatter = create_host_buffer<idx_t>(static_cast<size_t>(n_nodes));
  idx_t *const d_scatter = scatter->data();
  for (ptrdiff_t i = 0; i < n_nodes; ++i) {
    d_scatter[i] = invalid_idx<idx_t>();
  }

  const size_t n_blocks = mesh.n_blocks();
  std::vector<idx_t **> elems(n_blocks);
  std::vector<int> nxe(n_blocks);
  std::vector<ptrdiff_t> cursor(n_blocks, 0);
  for (size_t b = 0; b < n_blocks; ++b) {
    elems[b] = mesh.elements(static_cast<block_idx_t>(b))->data();
    nxe[b] = mesh.n_nodes_per_element(static_cast<block_idx_t>(b));
  }

  idx_t next = 0;
  for (ptrdiff_t i = 0; i < n_total; ++i) {
    const size_t b = static_cast<size_t>(element_block[order[i]]);
    const ptrdiff_t e = cursor[b]++;
    for (int d = 0; d < nxe[b]; ++d) {
      idx_t &node = d_scatter[elems[b][d][e]];
      if (node == invalid_idx<idx_t>()) {
        node = next++;
      }
    }
  }
  for (ptrdiff_t i = 0; i < n_nodes; ++i) {
    if (d_scatter[i] == invalid_idx<idx_t>()) {
      d_scatter[i] = next++;
    }
  }
  return scatter;
}

// The hierarchical numbering of a semi-structured block, level by level along its elements.
SharedBuffer<idx_t> number_nodes_by_level(const Mesh &mesh) {
  const ptrdiff_t n_nodes = mesh.n_nodes();
  const ptrdiff_t n_elements = mesh.n_elements(0);
  const int nxe = mesh.n_nodes_per_element(0);
  idx_t *const *const elems = mesh.elements(0)->data();

  auto renumbered = create_host_buffer<idx_t>(nxe, n_elements);
  for (int d = 0; d < nxe; ++d) {
    memcpy(renumbered->data()[d], elems[d],
           static_cast<size_t>(n_elements) * sizeof(idx_t));
  }
  if (semistructured_hierarchical_renumbering(
          mesh.element_type(0), semistructured_level(mesh), n_nodes, renumbered,
          false) != SMESH_SUCCESS) {
    return nullptr;
  }

  auto scatter = create_host_buffer<idx_t>(static_cast<size_t>(n_nodes));
  idx_t *const d_scatter = scatter->data();
  for (ptrdiff_t i = 0; i < n_nodes; ++i) {
    d_scatter[i] = invalid_idx<idx_t>();
  }
  idx_t next = 0;
  for (int d = 0; d < nxe; ++d) {
    const idx_t *const to = renumbered->data()[d];
    for (ptrdiff_t e = 0; e < n_elements; ++e) {
      d_scatter[elems[d][e]] = to[e];
      next = std::max(next, static_cast<idx_t>(to[e] + 1));
    }
  }
  for (ptrdiff_t i = 0; i < n_nodes; ++i) {
    if (d_scatter[i] == invalid_idx<idx_t>()) {
      d_scatter[i] = next++;
    }
  }
  return scatter;
}

int reorder_serial(
    const std::string &ordering_type, Mesh &mesh,
    const std::vector<std::shared_ptr<Sideset>> &sidesets) {
  std::map<std::string,
           std::function<int(
               const ptrdiff_t, const geom_t *const SMESH_RESTRICT,
               const geom_t *const SMESH_RESTRICT,
               const geom_t *const SMESH_RESTRICT, u32 *const SMESH_RESTRICT)>>
      encode_functions = {
          {"morton3",
           [](const ptrdiff_t n_points, const geom_t *const SMESH_RESTRICT x,
              const geom_t *const SMESH_RESTRICT y,
              const geom_t *const SMESH_RESTRICT z,
              u32 *const SMESH_RESTRICT encoding) {
             return encode_morton3<geom_t>(n_points, x, y, z, encoding);
           }},
          {"hilbert3",
           [](const ptrdiff_t n_points, const geom_t *const SMESH_RESTRICT x,
              const geom_t *const SMESH_RESTRICT y,
              const geom_t *const SMESH_RESTRICT z,
              u32 *const SMESH_RESTRICT encoding) {
             return encode_hilbert3<geom_t>(n_points, x, y, z, encoding);
           }},
          {"cartesian3",
           [&](const ptrdiff_t n_points, const geom_t *const SMESH_RESTRICT x,
               const geom_t *const SMESH_RESTRICT y,
               const geom_t *const SMESH_RESTRICT z,
               u32 *const SMESH_RESTRICT encoding) {
             int fast = 0;
             int mid = 1;
             int slow = 2;
             return encode_cartesian3<geom_t>(n_points, x, y, z, fast, mid,
                                              slow, encoding);
           }},
          {"random3", encode_random3<geom_t>}};

  auto iter = encode_functions.find(ordering_type);
  if (iter == encode_functions.end()) {
    SMESH_ERROR("Invalid ordering type");
    return SMESH_FAILURE;
  }

  const int spatial_dim = mesh.spatial_dimension();
  const ptrdiff_t n_total = mesh.n_elements();
  const size_t n_blocks = mesh.n_blocks();
  geom_t *const *const pts = mesh.points()->data();

  std::vector<ptrdiff_t> offset(n_blocks + 1, 0);
  std::vector<int> nxe(n_blocks);
  std::vector<idx_t **> elems(n_blocks);
  for (size_t b = 0; b < n_blocks; ++b) {
    const block_idx_t bid = static_cast<block_idx_t>(b);
    nxe[b] = mesh.n_nodes_per_element(bid);
    elems[b] = mesh.elements(bid)->data();
    offset[b + 1] = offset[b] + mesh.n_elements(bid);
  }

  if (n_total == 0) {
    return SMESH_SUCCESS;
  }

  auto bary = create_host_buffer<geom_t>(3, static_cast<size_t>(n_total));
  geom_t **d_b = bary->data();
  for (size_t b = 0; b < n_blocks; ++b) {
    const ptrdiff_t n_e = offset[b + 1] - offset[b];
    if (n_e == 0) {
      continue;
    }
    geom_t *slice[3] = {d_b[0] + offset[b], d_b[1] + offset[b],
                        d_b[2] + offset[b]};
    barycenters(nxe[b], n_e, elems[b], spatial_dim, pts, slice);
  }
  if (spatial_dim < 3) {
    std::memset(d_b[2], 0, static_cast<size_t>(n_total) * sizeof(geom_t));
  }

  auto encoding = create_host_buffer<u32>(static_cast<size_t>(n_total));
  u32 *d_enc = encoding->data();
  SMESH_CATCH(iter->second(n_total, d_b[0], d_b[1], d_b[2], d_enc));

  auto idx = create_host_buffer<idx_t>(static_cast<size_t>(n_total));
  idx_t *d_idx = idx->data();
  argsort(n_total, d_enc, d_idx);

  auto concat_block_buf =
      create_host_buffer<block_idx_t>(static_cast<size_t>(n_total));
  block_idx_t *concat_block = concat_block_buf->data();
  for (size_t b = 0; b < n_blocks; ++b) {
    const block_idx_t bid = static_cast<block_idx_t>(b);
    for (ptrdiff_t e = offset[b]; e < offset[b + 1]; ++e) {
      concat_block[e] = bid;
    }
  }

  std::vector<SharedBuffer<element_idx_t>> gathers(n_blocks);
  std::vector<ptrdiff_t> cursor(n_blocks, 0);
  for (size_t b = 0; b < n_blocks; ++b) {
    const ptrdiff_t n_e = offset[b + 1] - offset[b];
    if (n_e > 0) {
      gathers[b] = create_host_buffer<element_idx_t>(static_cast<size_t>(n_e));
    }
  }
  for (ptrdiff_t i = 0; i < n_total; ++i) {
    const ptrdiff_t orig = static_cast<ptrdiff_t>(d_idx[i]);
    const size_t b = static_cast<size_t>(concat_block[orig]);
    gathers[b]->data()[cursor[b]++] = static_cast<element_idx_t>(orig - offset[b]);
  }
  for (size_t b = 0; b < n_blocks; ++b) {
    if (gathers[b]) {
      SMESH_CATCH(mesh.reorder_elements(static_cast<block_idx_t>(b), gathers[b], sidesets));
    }
  }

  auto scatter = n_blocks == 1 && is_semistructured_type(mesh.element_type(0))
                     ? number_nodes_by_level(mesh)
                     : number_nodes_by_first_use(mesh, n_total, d_idx, concat_block);
  return scatter ? mesh.renumber_nodes(scatter) : SMESH_FAILURE;
}

#ifdef SMESH_ENABLE_MPI
int encode_with_bbox(
    const std::string &ordering_type, const ptrdiff_t n,
    const geom_t *const x, const geom_t *const y, const geom_t *const z,
    const geom_t x_min, const geom_t x_max, const geom_t y_min,
    const geom_t y_max, const geom_t z_min, const geom_t z_max,
    u32 *const encoding) {
  if (ordering_type == "morton3") {
    return encode_morton3<geom_t>(n, x, y, z, x_min, x_max, y_min, y_max,
                                  z_min, z_max, encoding);
  }
  if (ordering_type == "hilbert3") {
    return encode_hilbert3<geom_t>(n, x, y, z, x_min, x_max, y_min, y_max,
                                   z_min, z_max, encoding);
  }
  if (ordering_type == "cartesian3") {
    return encode_cartesian3<geom_t>(n, x, y, z, x_min, x_max, y_min, y_max,
                                     z_min, z_max, 0, 1, 2, encoding);
  }
  if (ordering_type == "random3") {
    return encode_random3<geom_t>(n, x, y, z, encoding);
  }
  SMESH_ERROR("Invalid ordering type");
  return SMESH_FAILURE;
}

void argsort_segment(const u32 *const keys, const ptrdiff_t lo,
                     const ptrdiff_t hi, element_idx_t *const gather) {
  const ptrdiff_t n = hi - lo;
  if (n <= 0) {
    return;
  }
  auto tmp = create_host_buffer<idx_t>(static_cast<size_t>(n));
  idx_t *d_tmp = tmp->data();
  argsort(n, keys + lo, d_tmp);
  for (ptrdiff_t i = 0; i < n; ++i) {
    gather[lo + i] = static_cast<element_idx_t>(lo + d_tmp[i]);
  }
}

void permute_large_idx(const ptrdiff_t n, large_idx_t *const arr,
                       const element_idx_t *const gather, const ptrdiff_t gather_off,
                       const ptrdiff_t gather_base) {
  if (n <= 0 || !arr) {
    return;
  }
  auto tmp = create_host_buffer<large_idx_t>(static_cast<size_t>(n));
  large_idx_t *d_tmp = tmp->data();
  memcpy(d_tmp, arr, static_cast<size_t>(n) * sizeof(large_idx_t));
  for (ptrdiff_t i = 0; i < n; ++i) {
    arr[i] = d_tmp[static_cast<ptrdiff_t>(gather[gather_off + i]) - gather_base];
  }
}

int reorder_distributed(
    const std::string &ordering_type, Mesh &mesh,
    const std::vector<std::shared_ptr<Sideset>> &sidesets) {
  if (ordering_type != "morton3" && ordering_type != "hilbert3" &&
      ordering_type != "cartesian3" && ordering_type != "random3") {
    SMESH_ERROR("Invalid ordering type");
    return SMESH_FAILURE;
  }

  const int spatial_dim = mesh.spatial_dimension();
  const ptrdiff_t n_total = mesh.n_elements();
  const size_t n_blocks = mesh.n_blocks();
  geom_t *const *const pts = mesh.points()->data();
  MPI_Comm comm = mesh.comm()->get();

  std::vector<ptrdiff_t> offset(n_blocks + 1, 0);
  std::vector<int> nxe(n_blocks);
  std::vector<idx_t **> elems(n_blocks);
  std::vector<ptrdiff_t> n_ons(n_blocks, 0);
  std::vector<ptrdiff_t> n_owned(n_blocks, 0);
  std::vector<ptrdiff_t> n_ghosts(n_blocks, 0);
  for (size_t b = 0; b < n_blocks; ++b) {
    const block_idx_t bid = static_cast<block_idx_t>(b);
    auto block = mesh.block(b);
    nxe[b] = mesh.n_nodes_per_element(bid);
    elems[b] = mesh.elements(bid)->data();
    const ptrdiff_t n_e = mesh.n_elements(bid);
    offset[b + 1] = offset[b] + n_e;
    n_owned[b] = block->n_elements_owned();
    n_ghosts[b] = block->n_elements_ghosts();
    if (n_owned[b] == 0 && n_ghosts[b] == 0) {
      n_owned[b] = n_e;
    }
    n_ons[b] = n_owned[b] - block->n_elements_shared();
  }

  auto bary = n_total > 0
                  ? create_host_buffer<geom_t>(3, static_cast<size_t>(n_total))
                  : nullptr;
  geom_t **d_b = bary ? bary->data() : nullptr;
  if (n_total > 0) {
    for (size_t b = 0; b < n_blocks; ++b) {
      const ptrdiff_t n_e = offset[b + 1] - offset[b];
      if (n_e == 0) {
        continue;
      }
      geom_t *slice[3] = {d_b[0] + offset[b], d_b[1] + offset[b],
                          d_b[2] + offset[b]};
      barycenters(nxe[b], n_e, elems[b], spatial_dim, pts, slice);
    }
    if (spatial_dim < 3) {
      std::memset(d_b[2], 0, static_cast<size_t>(n_total) * sizeof(geom_t));
    }
  }

  geom_t local_min[3] = {std::numeric_limits<geom_t>::max(),
                         std::numeric_limits<geom_t>::max(),
                         std::numeric_limits<geom_t>::max()};
  geom_t local_max[3] = {std::numeric_limits<geom_t>::lowest(),
                         std::numeric_limits<geom_t>::lowest(),
                         std::numeric_limits<geom_t>::lowest()};
  if (n_total > 0) {
    for (int d = 0; d < 3; ++d) {
      for (ptrdiff_t i = 0; i < n_total; ++i) {
        local_min[d] = std::min(local_min[d], d_b[d][i]);
        local_max[d] = std::max(local_max[d], d_b[d][i]);
      }
    }
  }
  geom_t global_min[3];
  geom_t global_max[3];
  SMESH_MPI_CATCH(MPI_Allreduce(local_min, global_min, 3, mpi_type<geom_t>(),
                                MPI_MIN, comm));
  SMESH_MPI_CATCH(MPI_Allreduce(local_max, global_max, 3, mpi_type<geom_t>(),
                                MPI_MAX, comm));

  if (n_total == 0) {
    return SMESH_SUCCESS;
  }

  auto encoding = create_host_buffer<u32>(static_cast<size_t>(n_total));
  u32 *d_enc = encoding->data();
  SMESH_CATCH(encode_with_bbox(ordering_type, n_total, d_b[0], d_b[1], d_b[2],
                               global_min[0], global_max[0], global_min[1],
                               global_max[1], global_min[2], global_max[2],
                               d_enc));

  for (size_t b = 0; b < n_blocks; ++b) {
    const ptrdiff_t n_e = offset[b + 1] - offset[b];
    if (n_e == 0) {
      continue;
    }
    auto gather_buf = create_host_buffer<element_idx_t>(static_cast<size_t>(n_e));
    element_idx_t *d_gather = gather_buf->data();
    const u32 *keys = d_enc + offset[b];
    argsort_segment(keys, 0, n_ons[b], d_gather);
    argsort_segment(keys, n_ons[b], n_owned[b], d_gather);
    argsort_segment(keys, n_owned[b], n_e, d_gather);

    SMESH_CATCH(mesh.reorder_elements(static_cast<block_idx_t>(b), gather_buf, sidesets));

    auto block = mesh.block(b);
    if (block->element_mapping() && n_owned[b] > 0) {
      permute_large_idx(n_owned[b], block->element_mapping()->data(), d_gather,
                        0, 0);
    }
    if (block->aura_element_mapping() && n_ghosts[b] > 0) {
      permute_large_idx(n_ghosts[b], block->aura_element_mapping()->data(),
                        d_gather, n_owned[b], n_owned[b]);
    }
  }

  if (n_blocks > 1 && mesh.distributed()) {
    auto dist = mesh.distributed();
    auto emap = dist->element_mapping();
    auto amap = dist->aura_element_mapping();
    ptrdiff_t wo = 0;
    ptrdiff_t wa = 0;
    for (size_t b = 0; b < n_blocks; ++b) {
      auto block = mesh.block(b);
      if (n_owned[b] > 0 && block->element_mapping() && emap) {
        memcpy(emap->data() + wo, block->element_mapping()->data(),
               static_cast<size_t>(n_owned[b]) * sizeof(large_idx_t));
        wo += n_owned[b];
      }
      if (n_ghosts[b] > 0 && block->aura_element_mapping() && amap) {
        memcpy(amap->data() + wa, block->aura_element_mapping()->data(),
               static_cast<size_t>(n_ghosts[b]) * sizeof(large_idx_t));
        wa += n_ghosts[b];
      }
    }
  }

  return SMESH_SUCCESS;
}
#endif

} // namespace

int SFC::reorder(Mesh &mesh, const std::vector<std::shared_ptr<Sideset>> &sidesets) {
  SMESH_TRACE_SCOPE("SFC::reorder");
#ifdef SMESH_ENABLE_MPI
  if (mesh.is_distributed() && mesh.comm() && mesh.comm()->size() > 1) {
    return reorder_distributed(impl_->ordering_type, mesh, sidesets);
  }
#endif
  return reorder_serial(impl_->ordering_type, mesh, sidesets);
}
} // namespace smesh
