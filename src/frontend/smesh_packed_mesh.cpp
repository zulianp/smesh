#include "smesh_packed_mesh.hpp"
#include "smesh_env.hpp"
#include "smesh_mask.hpp"
#include "smesh_glob.hpp"
#include "smesh_buffer.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace smesh {

template <typename pack_idx_t> class PackedMesh<pack_idx_t>::Block {
public:
  ptrdiff_t n_packs;
  ptrdiff_t elements_per_pack;

  // How much of the block the packs actually cover. On a serial mesh this is every
  // element and every node, and everything below behaves exactly as it always has.
  //
  // On a distributed mesh the packs cover every element, and the nodes they renumber are
  // the owned-not-shared prefix, for an ownership coupling that is invisible from this file. A rank's ghost entries name
  // nodes by GLOBAL owned index -- exchange_create turns them into local ones by
  // subtracting node_offsets[rank] -- so the position a node holds inside its owner's
  // owned block is a number other ranks have already recorded. Renumbering a node that
  // some other rank references therefore silently redirects that rank's gather, and no
  // local check can see it.
  //
  // Owned-not-shared is exactly the set that cannot be referenced: a node is shared iff
  // one of its incident elements belongs to another rank, so a node that is owned and
  // not shared has every incident element here and appears in nobody's ghost list.
  // Permuting that prefix is invisible off-rank, which is what keeps packing a local
  // operation needing no collective and no rebuilt Exchange. Shared, ghost and aura
  // nodes keep their positions; the shared and aura elements are packed with them as
  // pack ghosts.
  ptrdiff_t n_packed_elements{0};
  ptrdiff_t n_packable_nodes{0};

  std::shared_ptr<Mesh::Block> block;
  SharedBuffer<pack_idx_t *> packed_elements;

  SharedBuffer<ptrdiff_t> owned_nodes_ptr;
  SharedBuffer<ptrdiff_t> n_shared;
  SharedBuffer<ptrdiff_t> ghost_ptr;
  SharedBuffer<idx_t> ghost_idx;
  SharedBuffer<ptrdiff_t> ghost_reduce_ptr;
  SharedBuffer<ptrdiff_t> ghost_reduce_idx;
  SharedBuffer<idx_t> ghost_reduce_dest;

  int write(const Path &path) const {
    // `ptrdiff_t` has no TypeToString specialization: it cannot have one
    // portably, because on LP64 Linux it is the same type as i64 (both `long`)
    // while on macOS it is `long` and i64 is `long long`. Left unspecialized it
    // falls back to "raw", which would name these files differently per
    // platform, so name them by the i64 they actually are.
    static_assert(sizeof(ptrdiff_t) == sizeof(i64),
                  "ptrdiff_t arrays are written as int64");
    const std::string ptrdiff_ext = std::string(TypeToString<i64>::value());

    packed_elements->to_files(path / ("i%d." + std::string(TypeToString<pack_idx_t>::value())));
    owned_nodes_ptr->to_file(path / ("owned_nodes_ptr." + ptrdiff_ext));
    n_shared->to_file(path / ("n_shared." + ptrdiff_ext));
    ghost_ptr->to_file(path / ("ghost_ptr." + ptrdiff_ext));
    ghost_idx->to_file(path / ("ghost_idx." + std::string(TypeToString<idx_t>::value())));
    if (ghost_reduce_ptr) {
      ghost_reduce_ptr->to_file(path / ("ghost_reduce_ptr." + ptrdiff_ext));
      ghost_reduce_idx->to_file(path / ("ghost_reduce_idx." + ptrdiff_ext));
      ghost_reduce_dest->to_file(path / ("ghost_reduce_dest." + std::string(TypeToString<idx_t>::value())));
    }
    return SMESH_SUCCESS;
  }

  size_t nbytes() const {
    size_t n = packed_elements->nbytes() + owned_nodes_ptr->nbytes() + ghost_ptr->nbytes() +
               ghost_idx->nbytes() + n_shared->nbytes();
    if (ghost_reduce_ptr) {
      n += ghost_reduce_ptr->nbytes() + ghost_reduce_idx->nbytes() + ghost_reduce_dest->nbytes();
    }
    return n;
  }

  void print(std::ostream &os = std::cout, const int verbosity = 0) const {
    os << "--------------------" << std::endl;
    os << "| PackedMesh |" << std::endl;
    os << "n_packs: " << n_packs << std::endl;
    os << "elements_per_pack: " << elements_per_pack << std::endl;
    os << "Memory PackedMesh: " << (nbytes() / 1204.0) << " KB" << std::endl;
    os << "Original:      " << (block->elements()->nbytes() / 1204.0) << " KB"
       << std::endl;
    os << "--------------------" << std::endl;

    if(verbosity > 0) {

      auto b_owned_nodes_ptr = owned_nodes_ptr->data();
      auto b_ghost_ptr = ghost_ptr->data();
      auto b_ghost_idx = ghost_idx->data();
      ptrdiff_t size_buff = b_owned_nodes_ptr[n_packs];
      auto nodes = smesh::create_host_buffer<idx_t>(size_buff);
      auto b_nodes = nodes->data();

      for(ptrdiff_t p = 0; p < n_packs; p++) {
        // Consruct local 2 global index map for printing
        const ptrdiff_t owned_start = b_owned_nodes_ptr[p];
        const ptrdiff_t owned_end = b_owned_nodes_ptr[p + 1];

        for(ptrdiff_t i = owned_start; i < owned_end; i++) {
          b_nodes[i - owned_start] = i;
        }

        const ptrdiff_t ghost_start = b_ghost_ptr[p];
        const ptrdiff_t ghost_end = b_ghost_ptr[p + 1];

        for(ptrdiff_t i = ghost_start; i < ghost_end; i++) {
          b_nodes[owned_end + i - ghost_start] = b_ghost_idx[i];
        }

        os << "Pack " << p << ":" << std::endl;
        
        for(int v = 0; v < block->n_nodes_per_element(); v++) {
        for(ptrdiff_t e = 0; e < elements_per_pack; e++) {
          
            os << b_nodes[packed_elements->data()[v][e]] << " ";
          }
          os << std::endl;
        }
      }
      // packed_elements->print(os);
    }
  }

  void identify_owner(const ptrdiff_t pack_offset,
                      const SharedBuffer<idx_t> &node_owner,
                      const SharedBuffer<mask_t> &owned_flag) {
    auto d_elements = block->elements()->data();
    const int nxe = block->n_nodes_per_element();
    const ptrdiff_t nelements = n_packed_elements;

    auto d_node_owner = node_owner->data();
    auto d_owned_flag = owned_flag->data();

    for (ptrdiff_t p = 0; p < n_packs; p++) {
      const ptrdiff_t start = p * elements_per_pack;
      const ptrdiff_t end = std::min(nelements, (p + 1) * elements_per_pack);

      for (ptrdiff_t e = start; e < end; e++) {
        for (int v = 0; v < nxe; v++) {
          const idx_t node = d_elements[v][e];
          // A node past the packable prefix is left to no pack at all. It keeps its
          // number and becomes a pack ghost, which the format already represents at
          // arbitrary non-contiguous indices.
          if (node >= n_packable_nodes) {
            continue;
          }
          if (!mask_get(node, d_owned_flag)) {
            d_node_owner[node] = p + pack_offset;
            mask_set(node, d_owned_flag);
          }
        }
      }
    }
  }

  void identify_shared(const ptrdiff_t pack_offset,
                       const SharedBuffer<idx_t> &node_owner,
                       const SharedBuffer<mask_t> &shared_flag) {
    auto d_node_owner = node_owner->data();
    auto d_shared_flag = shared_flag->data();
    auto d_elements = block->elements()->data();
    const int nxe = block->n_nodes_per_element();
    const ptrdiff_t nelements = n_packed_elements;

    for (ptrdiff_t p = 0; p < n_packs; p++) {
      const ptrdiff_t start = p * elements_per_pack;
      const ptrdiff_t end = std::min(nelements, (p + 1) * elements_per_pack);

      for (ptrdiff_t e = start; e < end; e++) {
        for (int v = 0; v < nxe; v++) {
          const idx_t node = d_elements[v][e];

          // Unclaimed nodes carry the -1 sentinel rather than a pack id, so they are
          // not "shared between packs" -- they belong to none. Flagging them here would
          // put them in a pack's shared tail, which is a range of OWNED nodes.
          if (d_node_owner[node] < 0) {
            continue;
          }

          if (d_node_owner[node] != p + pack_offset) {
            mask_set(node, d_shared_flag);
          }
        }
      }
    }
  }

  ptrdiff_t construct_owned_shared_ghost_and_map(
      const ptrdiff_t pack_offset, const ptrdiff_t global_next_id,
      const SharedBuffer<idx_t> &node_map,
      const SharedBuffer<idx_t> &node_owner,
      const SharedBuffer<mask_t> &shared_flag) {
    auto d_node_map = node_map->data();
    auto d_elements = block->elements()->data();
    auto d_node_owner = node_owner->data();
    auto d_n_shared = n_shared->data();
    auto d_shared_flag = shared_flag->data();
    auto d_owned_nodes_ptr = owned_nodes_ptr->data();
    auto d_ghost_ptr = ghost_ptr->data();

    const int nxe = block->n_nodes_per_element();
    const ptrdiff_t nelements = n_packed_elements;
    const ptrdiff_t nnodes = node_map->size();

    SharedBuffer<mask_t> selected =
        smesh::create_host_buffer<mask_t>(mask_count(nnodes));
    auto d_selected = selected->data();

    // The packs' owned ranges are mesh node ids: a later block's start where the
    // earlier blocks' owned nodes end, not at zero.
    d_owned_nodes_ptr[0] = global_next_id;
    ptrdiff_t next_id = global_next_id;
    for (ptrdiff_t p = 0; p < n_packs; p++) {
      const ptrdiff_t start = p * elements_per_pack;
      const ptrdiff_t end = std::min(nelements, (p + 1) * elements_per_pack);

      ptrdiff_t nowned = 0;
      ptrdiff_t nshared = 0;

      // Clear all flags for this pack
      for (ptrdiff_t e = start; e < end; e++) {
        for (int v = 0; v < nxe; v++) {
          const idx_t node = d_elements[v][e];
          mask_unset(node, d_selected);
        }
      }

      // Identify owned and shared nodes
      for (ptrdiff_t e = start; e < end; e++) {
        for (int v = 0; v < nxe; v++) {
          const idx_t node = d_elements[v][e];

          if (!mask_get(node, d_selected)) {
            if (d_node_owner[node] == p + pack_offset) {
              nowned++;
              nshared += mask_get(node, d_shared_flag);
              mask_set(node, d_selected);
            }
          }
        }
      }

      // Clear all flags for this pack
      for (ptrdiff_t e = start; e < end; e++) {
        for (int v = 0; v < nxe; v++) {
          const idx_t node = d_elements[v][e];
          mask_unset(node, d_selected);
        }
      }

      ptrdiff_t owned_idx = next_id;
      ptrdiff_t shared_idx = next_id + (nowned - nshared);

      // Map nodes to packed indices
      for (ptrdiff_t e = start; e < end; e++) {
        for (int v = 0; v < nxe; v++) {
          const idx_t node = d_elements[v][e];
          bool is_selected = mask_get(node, d_selected);
          if (is_selected)
            continue;
          mask_set(node, d_selected);

          bool is_owned = d_node_owner[node] == p + pack_offset;
          bool is_shared = is_owned && mask_get(node, d_shared_flag);

          if (is_shared) {
            d_node_map[node] = shared_idx++;
            assert(d_node_map[node] < nnodes);
            assert(d_node_map[node] >= 0);
          } else if (is_owned) {
            d_node_map[node] = owned_idx++;
            assert(d_node_map[node] < nnodes);
            assert(d_node_map[node] >= 0);
          } else {
            d_ghost_ptr[p + 1]++;
          }
        }
      }

      next_id += nowned;

      // Accumulate
      d_owned_nodes_ptr[p + 1] = nowned + d_owned_nodes_ptr[p];
      d_n_shared[p] = nshared;
      d_ghost_ptr[p + 1] += d_ghost_ptr[p];
    }

    return next_id;
  }

  void pack(const std::shared_ptr<Mesh> &mesh, const ptrdiff_t pack_offset,
            const SharedBuffer<idx_t> &node_map,
            const SharedBuffer<idx_t> &node_owner,
            const SharedBuffer<mask_t> &ghost_flag) {
    auto d_elements = block->elements()->data();
    auto d_packed_elements = this->packed_elements->data();
    auto d_owned_nodes_ptr = this->owned_nodes_ptr->data();
    // auto d_n_shared        = this->n_shared->data();
    auto d_ghost_ptr = this->ghost_ptr->data();
    auto d_node_map = node_map->data();
    auto d_node_owner = node_owner->data();

    const int nxe = block->n_nodes_per_element();
    const ptrdiff_t nelements = n_packed_elements;

    this->ghost_idx = smesh::create_host_buffer<idx_t>(d_ghost_ptr[n_packs]);
    auto d_ghost_idx = this->ghost_idx->data();
    auto d_ghost_flag = ghost_flag->data();

    memset(d_ghost_flag, 0, ghost_flag->nbytes());
    auto ghost_map = smesh::create_host_buffer<pack_idx_t>(mesh->n_nodes());
    auto d_ghost_map = ghost_map->data();

    for (ptrdiff_t p = 0; p < n_packs; p++) {
      const ptrdiff_t start = p * elements_per_pack;
      const ptrdiff_t end = std::min(nelements, (p + 1) * elements_per_pack);
      const ptrdiff_t nowned = d_owned_nodes_ptr[p + 1] - d_owned_nodes_ptr[p];

      pack_idx_t bkghosts = 0;
      for (int v = 0; v < nxe; v++) {
        for (ptrdiff_t e = start; e < end; e++) {
          const ptrdiff_t node = d_elements[v][e];
          bool is_owned = d_node_owner[node] == p + pack_offset;

          assert(d_node_map[node] < mesh->n_nodes());

          if (is_owned) {
            d_packed_elements[v][e] =
                d_node_map[d_elements[v][e]] - d_owned_nodes_ptr[p];
            assert(d_packed_elements[v][e] + d_owned_nodes_ptr[p] ==
                   d_node_map[d_elements[v][e]]);
          } else {
            if (!mask_get(node, d_ghost_flag)) {
              d_ghost_map[node] = bkghosts++;
              d_ghost_idx[d_ghost_ptr[p] + d_ghost_map[node]] =
                  d_node_map[node];
              mask_set(node, d_ghost_flag);
            }

            d_packed_elements[v][e] = nowned + d_ghost_map[node];
          }
        }
      }

      assert(bkghosts == d_ghost_ptr[p + 1] - d_ghost_ptr[p]);
      memset(d_ghost_flag, 0, ghost_flag->nbytes());
    }
  }

  void build_ghost_reduce() {
    const ptrdiff_t n_entries = ghost_ptr->data()[n_packs];
    auto d_ghost_idx = ghost_idx->data();

    std::vector<std::pair<idx_t, ptrdiff_t>> pairs((size_t)n_entries);
    for (ptrdiff_t j = 0; j < n_entries; ++j) {
      pairs[(size_t)j] = std::make_pair(d_ghost_idx[j], j);
    }
    std::sort(pairs.begin(), pairs.end());

    ptrdiff_t n_dest = 0;
    for (ptrdiff_t j = 0; j < n_entries;) {
      const idx_t dest = pairs[(size_t)j].first;
      ++n_dest;
      while (j < n_entries && pairs[(size_t)j].first == dest) {
        ++j;
      }
    }

    ghost_reduce_ptr = smesh::create_host_buffer<ptrdiff_t>(n_dest + 1);
    ghost_reduce_idx = smesh::create_host_buffer<ptrdiff_t>(n_entries);
    ghost_reduce_dest = smesh::create_host_buffer<idx_t>(n_dest);

    auto d_ptr = ghost_reduce_ptr->data();
    auto d_idx = ghost_reduce_idx->data();
    auto d_dest = ghost_reduce_dest->data();

    ptrdiff_t row = 0;
    ptrdiff_t pos = 0;
    d_ptr[0] = 0;
    for (ptrdiff_t j = 0; j < n_entries;) {
      const idx_t dest = pairs[(size_t)j].first;
      d_dest[row] = dest;
      while (j < n_entries && pairs[(size_t)j].first == dest) {
        d_idx[pos++] = pairs[(size_t)j].second;
        ++j;
      }
      d_ptr[++row] = pos;
    }
  }
};

// The elements per pack by default, `most` at most. Threads share the packs out, and a count that they divide leaves
// none waiting: multiples of 144 suit 12, 16, 18, 24, 36, 48 and 72 threads. Not the threads of this run: the packs
// number the nodes. Measured on Grace with 72 and 36 threads (HEX8, TET4, TET10; 0.07 to 8.5 million unknowns), 288
// is within a few percent of the best count, where as few packs as possible were up to 8 times slower.
// In whole blocks of the kernels' 16 lanes: the rest of a block is slower, and rounds differently.
static ptrdiff_t shareable_pack_size(const ptrdiff_t n_elements, const ptrdiff_t most) {
  constexpr ptrdiff_t shared_by = 144, enough = 2 * shared_by, lanes = 16, fewest_elements = 4 * lanes;
  if (most < lanes) {
    return most;
  }
  const ptrdiff_t whole = most / lanes * lanes;
  const ptrdiff_t needed = (n_elements + whole - 1) / whole;
  const ptrdiff_t packs = std::max(enough, (needed + shared_by - 1) / shared_by * shared_by);
  const ptrdiff_t size = (n_elements + packs - 1) / packs;
  return std::min(whole, std::max(fewest_elements, (size + lanes - 1) / lanes * lanes));
}

template <typename pack_idx_t> class PackedMesh<pack_idx_t>::Impl {
public:
  static const ptrdiff_t max_nodes_per_pack =
      std::numeric_limits<pack_idx_t>::max() + 1l;

  std::shared_ptr<Mesh> mesh;
  SharedBuffer<idx_t> node_map;
  SharedBuffer<geom_t *> reordered_points;
  bool synched_with_mesh{false};

  // New mesh data
  std::vector<std::shared_ptr<Block>> blocks;

  void init(const std::shared_ptr<Mesh> &mesh,
            const std::vector<std::string> &block_names,
            const bool modify_mesh,
            const int pack_size) {
    this->mesh = mesh;

    const ptrdiff_t SMESH_ELEMENTS_PER_PACK =
        smesh::Env::read("SMESH_ELEMENTS_PER_PACK", pack_size);

    node_map = smesh::create_host_buffer<idx_t>(mesh->n_nodes());

    auto node_owner = smesh::create_host_buffer<idx_t>(mesh->n_nodes());
    auto flags = smesh::create_host_buffer<mask_t>(mask_count(mesh->n_nodes()));

    // create_host_buffer calloc's, so an untouched entry reads as 0 -- which is a VALID
    // pack id, not an absence. Every node a pack never claims has to say so explicitly or
    // it silently passes for a node owned by pack 0.
    {
      auto d_node_owner = node_owner->data();
      const ptrdiff_t nnodes = mesh->n_nodes();
      for (ptrdiff_t i = 0; i < nnodes; i++) {
        d_node_owner[i] = -1;
      }
    }

    // See Block::n_packed_elements for why the distributed case stops at the
    // owned-not-shared prefix. At one rank, and on any serial mesh, these are the whole
    // mesh and everything below is unchanged.
    const bool distributed = mesh->is_distributed();
    const ptrdiff_t n_packable_nodes =
        distributed ? mesh->distributed()->n_nodes_owned_not_shared()
                    : mesh->n_nodes();

    // Construct packed blocks storage
    ptrdiff_t pack_offset = 0;
    for (auto &block : mesh->blocks(block_names)) {
      auto packed_block = std::make_shared<Block>();
      packed_block->block = block;
      packed_block->n_packable_nodes = n_packable_nodes;

      // Every element, the shared and aura ones too: a kernel walking the packs computes
      // the whole block, as one over the element arrays does, so every owned row is complete
      // without a reduction across ranks. Only the nodes are restricted (n_packable_nodes):
      // the shared, ghost and aura nodes of these elements are pack ghosts and keep their
      // positions.
      const ptrdiff_t n_packed = block->n_elements();
      packed_block->n_packed_elements = n_packed;

      if (n_packed == 0) {
        // A rank can legitimately own no unshared element of a block. Guarded because
        // elements_per_pack divides by n_packs, which is zero here.
        packed_block->n_packs = 0;
        packed_block->elements_per_pack = 0;
        packed_block->packed_elements = smesh::create_host_buffer<pack_idx_t>(
            block->n_nodes_per_element(), 0);
        packed_block->owned_nodes_ptr = smesh::create_host_buffer<ptrdiff_t>(1);
        packed_block->n_shared = smesh::create_host_buffer<ptrdiff_t>(0);
        packed_block->ghost_ptr = smesh::create_host_buffer<ptrdiff_t>(1);
        blocks.push_back(packed_block);
        continue;
      }

      if (SMESH_ELEMENTS_PER_PACK) {
        // As few packs as the index type allows, of this size at most.
        const ptrdiff_t needed = (n_packed * block->n_nodes_per_element() +
                                  max_nodes_per_pack - 1) /
                                 max_nodes_per_pack;
        packed_block->elements_per_pack = std::min(
            (n_packed + needed - 1) / needed, SMESH_ELEMENTS_PER_PACK);
      } else {
        packed_block->elements_per_pack = shareable_pack_size(
            n_packed, max_nodes_per_pack / block->n_nodes_per_element());
      }
      // None of them empty.
      packed_block->n_packs = (n_packed + packed_block->elements_per_pack - 1) /
                              packed_block->elements_per_pack;

      assert(packed_block->elements_per_pack * block->n_nodes_per_element() <=
             max_nodes_per_pack);

      packed_block->packed_elements = smesh::create_host_buffer<pack_idx_t>(
          block->n_nodes_per_element(), n_packed);
      packed_block->owned_nodes_ptr =
          smesh::create_host_buffer<ptrdiff_t>(packed_block->n_packs + 1);
      packed_block->n_shared =
          smesh::create_host_buffer<ptrdiff_t>(packed_block->n_packs);
      packed_block->ghost_ptr =
          smesh::create_host_buffer<ptrdiff_t>(packed_block->n_packs + 1);

      blocks.push_back(packed_block);
      pack_offset += packed_block->n_packs;
    }

    pack_offset = 0;
    for (auto &packed_block : blocks) {
      packed_block->identify_owner(pack_offset, node_owner, flags);
      pack_offset += packed_block->n_packs;
    }

    memset(flags->data(), 0, flags->nbytes());

    pack_offset = 0;
    for (auto &packed_block : blocks) {
      packed_block->identify_shared(pack_offset, node_owner, flags);
      pack_offset += packed_block->n_packs;
    }

    pack_offset = 0;
    ptrdiff_t global_next_id = 0;
    for (auto &packed_block : blocks) {
      global_next_id = packed_block->construct_owned_shared_ghost_and_map(
          pack_offset, global_next_id, node_map, node_owner, flags);
      pack_offset += packed_block->n_packs;
    }

    // node_map has to be a permutation of [0, n_nodes): renumber_nodes writes
    // new_points[d][node_map[i]] for every i and asserts the index is in range, so a
    // node left without an id either trips that assert or corrupts the mesh quietly.
    //
    // The loops above give ids only to nodes some pack claimed, and two kinds of node
    // are below the bound and claimed by nobody. On a distributed mesh, an
    // owned-not-shared node whose incident elements are all SHARED elements is never
    // visited, because the packs cover the owned-not-shared element range. On any mesh,
    // a node touched by no element of the selected blocks is never visited either --
    // that one is a pre-existing hole, which previously left such a node mapped to 0 and
    // colliding with a real node.
    //
    // Both take the remaining ids in increasing node order, which keeps the map a
    // bijection. Nodes at or above the bound keep the number they have: that is the
    // whole point, since those are the ones other ranks can name.
    {
      auto d_node_map = node_map->data();
      auto d_node_owner = node_owner->data();
      const ptrdiff_t nnodes = mesh->n_nodes();
      ptrdiff_t next_id = global_next_id;
      for (ptrdiff_t node = 0; node < n_packable_nodes; node++) {
        if (d_node_owner[node] < 0) {
          d_node_map[node] = static_cast<idx_t>(next_id++);
        }
      }
      assert(next_id == n_packable_nodes);
      for (ptrdiff_t node = n_packable_nodes; node < nnodes; node++) {
        d_node_map[node] = static_cast<idx_t>(node);
      }
    }

    pack_offset = 0;
    for (auto &packed_block : blocks) {
      packed_block->pack(mesh, pack_offset, node_map, node_owner, flags);
      packed_block->build_ghost_reduce();
      pack_offset += packed_block->n_packs;
      packed_block->print();
    }

    if (modify_mesh) {
      mesh->renumber_nodes(node_map);
      reordered_points = mesh->points();
      synched_with_mesh = true;
      // node_map is KEPT. It used to be released here, which made both map_to_packed and
      // map_to_unpacked unusable in every configuration: they refuse unless
      // synched_with_mesh, and synched_with_mesh was set only on the branch that had just
      // freed the map they dereference. So one branch gave a null dereference and the
      // other an error, and the pair had no working path at all. The map is what
      // translates a caller's vector between mesh and packed numbering, so it has to
      // outlive the renumbering that made the two differ.
    } else {
      synched_with_mesh = false;
    }
  }

  void init_reordered_points() {
    if (!reordered_points) {
      reordered_points = smesh::zeros_like(mesh->points());
      auto d_reordered_points = reordered_points->data();
      auto d_points = mesh->points()->data();
      auto d_node_map = node_map->data();
      const ptrdiff_t nnodes = mesh->n_nodes();
      const int dim = mesh->spatial_dimension();

      for (int d = 0; d < dim; d++) {
        for (ptrdiff_t node = 0; node < nnodes; node++) {
          d_reordered_points[d][d_node_map[node]] = d_points[d][node];
        }
      }
    }
  }
};

template <typename pack_idx_t>
std::shared_ptr<Mesh> PackedMesh<pack_idx_t>::mesh() const {
  return impl_->mesh;
}

template <typename pack_idx_t>
SharedBuffer<idx_t> PackedMesh<pack_idx_t>::node_map() const {
  return impl_->node_map;
}

template <typename pack_idx_t> ptrdiff_t PackedMesh<pack_idx_t>::n_blocks() const {
  return impl_->blocks.size();
}
template <typename pack_idx_t>
const SharedBuffer<pack_idx_t *> &
PackedMesh<pack_idx_t>::elements(const int block_idx) const {
  return impl_->blocks[block_idx]->packed_elements;
}

template <typename pack_idx_t>
const SharedBuffer<ptrdiff_t> &
PackedMesh<pack_idx_t>::owned_nodes_ptr(const int block_idx) const {
  return impl_->blocks[block_idx]->owned_nodes_ptr;
}

template <typename pack_idx_t>
const SharedBuffer<ptrdiff_t> &
PackedMesh<pack_idx_t>::n_shared(const int block_idx) const {
  return impl_->blocks[block_idx]->n_shared;
}

template <typename pack_idx_t>
const SharedBuffer<ptrdiff_t> &
PackedMesh<pack_idx_t>::ghost_ptr(const int block_idx) const {
  return impl_->blocks[block_idx]->ghost_ptr;
}
template <typename pack_idx_t>
const SharedBuffer<idx_t> & PackedMesh<pack_idx_t>::ghost_idx(const int block_idx) const {
  return impl_->blocks[block_idx]->ghost_idx;
}

template <typename pack_idx_t>
const SharedBuffer<ptrdiff_t> &
PackedMesh<pack_idx_t>::ghost_reduce_ptr(const int block_idx) const {
  return impl_->blocks[block_idx]->ghost_reduce_ptr;
}

template <typename pack_idx_t>
const SharedBuffer<ptrdiff_t> &
PackedMesh<pack_idx_t>::ghost_reduce_idx(const int block_idx) const {
  return impl_->blocks[block_idx]->ghost_reduce_idx;
}

template <typename pack_idx_t>
const SharedBuffer<idx_t> &
PackedMesh<pack_idx_t>::ghost_reduce_dest(const int block_idx) const {
  return impl_->blocks[block_idx]->ghost_reduce_dest;
}

template <typename pack_idx_t>
ptrdiff_t PackedMesh<pack_idx_t>::n_ghost_entries(const int block_idx) const {
  const auto &gp = impl_->blocks[block_idx]->ghost_ptr;
  return gp->data()[impl_->blocks[block_idx]->n_packs];
}

template <typename pack_idx_t>
ptrdiff_t PackedMesh<pack_idx_t>::n_ghost_reduce_rows(const int block_idx) const {
  const auto &dest = impl_->blocks[block_idx]->ghost_reduce_dest;
  return dest ? (ptrdiff_t)dest->size() : 0;
}

template <typename pack_idx_t>
std::string PackedMesh<pack_idx_t>::block_name(const int block_idx) const {
  return impl_->blocks[block_idx]->block->name();
}

template <typename pack_idx_t>
PackedMesh<pack_idx_t>::PackedMesh() : impl_(std::make_unique<Impl>()) {}

template <typename pack_idx_t> PackedMesh<pack_idx_t>::~PackedMesh() = default;

template <typename pack_idx_t>
std::shared_ptr<PackedMesh<pack_idx_t>>
PackedMesh<pack_idx_t>::create(const std::shared_ptr<Mesh> &mesh,
                           const std::vector<std::string> &block_names,
                           const bool modify_mesh,
                           const int pack_size) {
  auto packed = std::make_shared<PackedMesh<pack_idx_t>>();
  packed->impl_->init(mesh, block_names, modify_mesh, pack_size);
  return packed;
}

template <typename pack_idx_t>
void PackedMesh<pack_idx_t>::map_to_packed(
    const real_t *const SMESH_RESTRICT values,
    real_t *const SMESH_RESTRICT out_values, const int block_size) const {
  if (!impl_->synched_with_mesh)
    SMESH_ERROR("Mesh is not synched! Cannot call this!\n");

  auto d_node_map = impl_->node_map->data();
  const ptrdiff_t nnodes = impl_->mesh->n_nodes();
  for (ptrdiff_t node = 0; node < nnodes; node++) {
    for (int v = 0; v < block_size; v++) {
      out_values[d_node_map[node] * block_size + v] =
          values[node * block_size + v];
    }
  }
}

template <typename pack_idx_t>
void PackedMesh<pack_idx_t>::map_to_unpacked(
    const real_t *const SMESH_RESTRICT values,
    real_t *const SMESH_RESTRICT out_values, const int block_size) const {
  if (!impl_->synched_with_mesh)
    SMESH_ERROR("Mesh is not synched! Cannot call this!\n");

  auto d_node_map = impl_->node_map->data();
  const ptrdiff_t nnodes = impl_->mesh->n_nodes();
  for (ptrdiff_t node = 0; node < nnodes; node++) {
    for (int v = 0; v < block_size; v++) {
      out_values[node * block_size + v] =
          values[d_node_map[node] * block_size + v];
    }
  }
}

template <typename pack_idx_t>
SharedBuffer<geom_t *> PackedMesh<pack_idx_t>::points() {
  impl_->init_reordered_points();

  return impl_->reordered_points;
}

template <typename pack_idx_t>
ptrdiff_t PackedMesh<pack_idx_t>::max_nodes_per_pack() const {
  return Impl::max_nodes_per_pack;
}

template <typename pack_idx_t>
ptrdiff_t PackedMesh<pack_idx_t>::n_packs(const int block_idx) const {
  return impl_->blocks[block_idx]->n_packs;
}

template <typename pack_idx_t>
ptrdiff_t PackedMesh<pack_idx_t>::n_elements_per_pack(const int block_idx) const {
  return impl_->blocks[block_idx]->elements_per_pack;
}

template <typename pack_idx_t>
ptrdiff_t PackedMesh<pack_idx_t>::n_packed_elements(const int block_idx) const {
  return impl_->blocks[block_idx]->n_packed_elements;
}

template <typename pack_idx_t>
int PackedMesh<pack_idx_t>::write(const Path &path) {

  auto node_map = impl_->node_map;
  auto reordered_points = impl_->reordered_points;

  create_directory(path);

  node_map->to_file(path / ("node_map." + std::string(TypeToString<idx_t>::value())));

  auto points = this->points();
  if (points) {   
    points->to_files(path / ("x%d." + std::string(TypeToString<geom_t>::value())));
  }

  for (auto &block : impl_->blocks) {
    auto block_path = path / block->block->name();
    create_directory(block_path);
    block->write(block_path);
  }

  return SMESH_SUCCESS;
}

template <typename pack_idx_t>
void PackedMesh<pack_idx_t>::print(std::ostream &os, const int verbosity) const {
  for (auto &block : impl_->blocks) {
    block->print(os, verbosity);
  }
}

template class PackedMesh<uint8_t>;
template class PackedMesh<int16_t>;
template class PackedMesh<uint16_t>;

} // namespace smesh
