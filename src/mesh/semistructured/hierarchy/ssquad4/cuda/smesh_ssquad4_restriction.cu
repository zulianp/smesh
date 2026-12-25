#include "smesh_ssquad4_restriction.cuh"

#include "smesh_cuda_base.cuh"
#include "smesh_macros.hpp"
#if defined(__HIP_PLATFORM_SPIRV__)
#include "smesh_context.hpp"
#endif
#include "smesh_ssquad4_inline.cuh"

#include <cassert>
#include <mutex>
#include <vector>

namespace smesh {
template <typename From, typename To>
__global__ void cu_ssquad4_hierarchical_restriction_kernel(
    const int level, const ptrdiff_t nelements, const ptrdiff_t stride,
    const idx_t *const SMESH_RESTRICT elements,
    const uint16_t *const SMESH_RESTRICT e2n_count, const int vec_size,
    const ptrdiff_t from_stride, const From *const SMESH_RESTRICT from,
    const ptrdiff_t to_stride, To *const SMESH_RESTRICT to) {
  const int corners[4] = {
      // Bottom
      cu_ssquad4_lidx(level, 0, 0), cu_ssquad4_lidx(level, level, 0),
      cu_ssquad4_lidx(level, level, level), cu_ssquad4_lidx(level, 0, level)};

  const scalar_t h = 1. / level;
  scalar_t acc[4];

  for (ptrdiff_t e = blockIdx.x * blockDim.x + threadIdx.x; e < nelements;
       e += blockDim.x * gridDim.x) {
    for (int d = 0; d < vec_size; d++) {
      for (int i = 0; i < 4; i++) {
        acc[i] = 0;
      }

      for (int yi = 0; yi < level + 1; yi++) {
        for (int xi = 0; xi < level + 1; xi++) {
          const int lidx = cu_ssquad4_lidx(level, xi, yi);
          const ptrdiff_t idx = elements[lidx * stride + e];

          const scalar_t x = xi * h;
          const scalar_t y = yi * h;

          // Evaluate Quad4 basis functions at x, y, z
          const scalar_t xm = (1 - x);
          const scalar_t ym = (1 - y);

          scalar_t f[4];
          f[0] = xm * ym; // (0, 0, 0)
          f[1] = x * ym;  // (1, 0, 0)
          f[2] = x * y;   // (1, 1, 0)
          f[3] = xm * y;  // (0, 1, 0)

          const ptrdiff_t global_from_idx = (idx * vec_size + d) * from_stride;
          const scalar_t val = from[global_from_idx] / e2n_count[idx];

          assert(from[global_from_idx] == from[global_from_idx]);
          assert(e2n_count[idx] > 0);
          assert(val == val);

          for (int i = 0; i < 4; i++) {
            acc[i] += f[i] * val;
          }
        }
      }

      for (int v = 0; v < 4; v++) {
        const ptrdiff_t global_to_idx =
            (elements[corners[v] * stride + e] * vec_size + d) * to_stride;
        atomicAdd(&to[global_to_idx], acc[v]);
      }
    }
  }
}

template <typename From, typename To>
static int cu_ssquad4_hierarchical_restriction_tpl(
    const int level, const ptrdiff_t nelements, const ptrdiff_t stride,
    const idx_t *const SMESH_RESTRICT elements,
    const uint16_t *const SMESH_RESTRICT element_to_node_incidence_count,
    const int vec_size, const ptrdiff_t from_stride,
    const From *const SMESH_RESTRICT from, const ptrdiff_t to_stride,
    To *const SMESH_RESTRICT to, void *stream) {
  SMESH_DEBUG_SYNCHRONIZE();

  // Hand tuned
  int block_size = 128;
#ifdef SMESH_USE_OCCUPANCY_MAX_POTENTIAL
  {
    int min_grid_size;
    cudaOccupancyMaxPotentialBlockSize(
        &min_grid_size, &block_size,
        cu_ssquad4_hierarchical_restriction_kernel<From, To>, 0, 0);
  }
#endif // SMESH_USE_OCCUPANCY_MAX_POTENTIAL

  ptrdiff_t n_blocks =
      MAX(ptrdiff_t(1), (nelements + block_size - 1) / block_size);

  cu_ssquad4_hierarchical_restriction_kernel<From, To><<<n_blocks, block_size, 0, (cudaStream_t)stream>>>(
          level, nelements, stride, elements, element_to_node_incidence_count, vec_size, from_stride, from, to_stride, to);

  SMESH_CHECK_LAUNCH(stream);
  return SMESH_SUCCESS;
}

int cu_ssquad4_hierarchical_restriction(
    const int level, const ptrdiff_t nelements, const ptrdiff_t stride,
    const idx_t *const SMESH_RESTRICT elements,
    const uint16_t *const SMESH_RESTRICT element_to_node_incidence_count,
    const int vec_size, const enum PrimitiveType from_type,
    const ptrdiff_t from_stride, const void *const SMESH_RESTRICT from,
    const enum PrimitiveType to_type, const ptrdiff_t to_stride,
    void *const SMESH_RESTRICT to, void *stream) {
  assert(from_type == to_type && "TODO mixed types!");
  if (from_type != to_type) {
    return SMESH_FAILURE;
  }

  switch (from_type) {
  case SMESH_DEFAULT: {
    return cu_ssquad4_hierarchical_restriction_tpl(
        level, nelements, stride, elements, element_to_node_incidence_count,
        vec_size, from_stride, (real_t *)from, to_stride, (real_t *)to, stream);
  }
  case SMESH_FLOAT32: {
    return cu_ssquad4_hierarchical_restriction_tpl(
        level, nelements, stride, elements, element_to_node_incidence_count,
        vec_size, from_stride, (float *)from, to_stride, (float *)to, stream);
  }
  case SMESH_FLOAT64: {
    return cu_ssquad4_hierarchical_restriction_tpl(
        level, nelements, stride, elements, element_to_node_incidence_count,
        vec_size, from_stride, (double *)from, to_stride, (double *)to, stream);
  }
  default: {
    SMESH_ERROR(
        "[Error]  cu_ssquad4_prolongation_tpl: not implemented for type "
        "%s "
        "(code %d)\n",
        to_string(from_type), from_type);
    assert(0);
    return SMESH_FAILURE;
  }
  }
}

template <typename From, typename To>
__global__ void cu_ssquad4_hierarchical_restriction_SoA_kernel(
    const int level, const ptrdiff_t nelements,
    idx_t **const SMESH_RESTRICT elements,
    const uint16_t *const SMESH_RESTRICT e2n_count, const int vec_size,
    const ptrdiff_t from_stride, const From *const SMESH_RESTRICT from,
    const ptrdiff_t to_stride, To *const SMESH_RESTRICT to) {
  const int corners[4] = {
      // Bottom
      cu_ssquad4_lidx(level, 0, 0), cu_ssquad4_lidx(level, level, 0),
      cu_ssquad4_lidx(level, level, level), cu_ssquad4_lidx(level, 0, level)};

  const scalar_t h = 1. / level;
  scalar_t acc[4];

  for (ptrdiff_t e = blockIdx.x * blockDim.x + threadIdx.x; e < nelements;
       e += blockDim.x * gridDim.x) {
    for (int d = 0; d < vec_size; d++) {
      for (int i = 0; i < 4; i++) {
        acc[i] = 0;
      }

      for (int yi = 0; yi < level + 1; yi++) {
        for (int xi = 0; xi < level + 1; xi++) {
          const int lidx = cu_ssquad4_lidx(level, xi, yi);
          const ptrdiff_t idx = elements[lidx][e];

          const scalar_t x = xi * h;
          const scalar_t y = yi * h;

          // Evaluate Quad4 basis functions at x, y, z
          const scalar_t xm = (1 - x);
          const scalar_t ym = (1 - y);

          scalar_t f[4];
          f[0] = xm * ym; // (0, 0, 0)
          f[1] = x * ym;  // (1, 0, 0)
          f[2] = x * y;   // (1, 1, 0)
          f[3] = xm * y;  // (0, 1, 0)

          const ptrdiff_t global_from_idx = (idx * vec_size + d) * from_stride;
          const scalar_t val = from[global_from_idx] / e2n_count[idx];

          assert(from[global_from_idx] == from[global_from_idx]);
          assert(e2n_count[idx] > 0);
          assert(val == val);

          for (int i = 0; i < 4; i++) {
            acc[i] += f[i] * val;
          }
        }
      }

      for (int v = 0; v < 4; v++) {
        const ptrdiff_t global_to_idx =
            (elements[corners[v]][e] * vec_size + d) * to_stride;
        atomicAdd(&to[global_to_idx], acc[v]);
      }
    }
  }
}

template <typename From, typename To>
static int cu_ssquad4_hierarchical_restriction_SoA_tpl(
    const int level, const ptrdiff_t nelements,
    idx_t **const SMESH_RESTRICT elements,
    const uint16_t *const SMESH_RESTRICT element_to_node_incidence_count,
    const int vec_size, const ptrdiff_t from_stride,
    const From *const SMESH_RESTRICT from, const ptrdiff_t to_stride,
    To *const SMESH_RESTRICT to, void *stream) {
  SMESH_DEBUG_SYNCHRONIZE();

  // Hand tuned
  int block_size = 128;
#ifdef SMESH_USE_OCCUPANCY_MAX_POTENTIAL
  {
    int min_grid_size;
    cudaOccupancyMaxPotentialBlockSize(
        &min_grid_size, &block_size,
        cu_ssquad4_hierarchical_restriction_SoA_kernel<From, To>, 0, 0);
  }
#endif // SMESH_USE_OCCUPANCY_MAX_POTENTIAL

  ptrdiff_t n_blocks =
      MAX(ptrdiff_t(1), (nelements + block_size - 1) / block_size);

  cu_ssquad4_hierarchical_restriction_SoA_kernel<From, To><<<n_blocks, block_size, 0, (cudaStream_t)stream>>>(
          level, nelements, elements, element_to_node_incidence_count, vec_size, from_stride, from, to_stride, to);

  SMESH_CHECK_LAUNCH(stream);
  return SMESH_SUCCESS;
}

int cu_ssquad4_hierarchical_restriction_SoA(
    const int level, const ptrdiff_t nelements,
    idx_t **const SMESH_RESTRICT elements,
    const uint16_t *const SMESH_RESTRICT element_to_node_incidence_count,
    const int vec_size, const enum PrimitiveType from_type,
    const ptrdiff_t from_stride, const void *const SMESH_RESTRICT from,
    const enum PrimitiveType to_type, const ptrdiff_t to_stride,
    void *const SMESH_RESTRICT to, void *stream) {
  assert(from_type == to_type && "TODO mixed types!");
  if (from_type != to_type) {
    return SMESH_FAILURE;
  }

  switch (from_type) {
  case SMESH_DEFAULT: {
    return cu_ssquad4_hierarchical_restriction_SoA_tpl(
        level, nelements, elements, element_to_node_incidence_count, vec_size,
        from_stride, (real_t *)from, to_stride, (real_t *)to, stream);
  }
  case SMESH_FLOAT32: {
    return cu_ssquad4_hierarchical_restriction_SoA_tpl(
        level, nelements, elements, element_to_node_incidence_count, vec_size,
        from_stride, (float *)from, to_stride, (float *)to, stream);
  }
  case SMESH_FLOAT64: {
    return cu_ssquad4_hierarchical_restriction_SoA_tpl(
        level, nelements, elements, element_to_node_incidence_count, vec_size,
        from_stride, (double *)from, to_stride, (double *)to, stream);
  }
  default: {
    SMESH_ERROR(
        "[Error]  cu_ssquad4_prolongation_tpl: not implemented for type "
        "%s "
        "(code %d)\n",
        to_string(from_type), from_type);
    assert(0);
    return SMESH_FAILURE;
  }
  }
}

static const int TILE_SIZE = 4;
#define ROUND_ROBIN(val, shift) ((val + shift) & (TILE_SIZE - 1))
#define ROUND_ROBIN_2(val, shift) ((val + shift) & (2 - 1))

static inline __device__ int is_even(const int v) { return !(v & 1); }
static inline __device__ int is_odd(const int v) { return (v & 1); }

// Each file's own (sshex8 has one with the same names): an anonymous namespace keeps the two apart.
namespace {

template <typename T> class ShapeInterpolation {
public:
  T *data{nullptr};
  size_t nodes{0};
  int stride{0};
  int steps{0};
  int padding{0};

  int init(const int steps_, const int padding_ = 0) {
    steps = steps_;
    padding = padding_;
    nodes = (steps + 1);
    stride = nodes + padding;
    std::vector<T> S_host(2 * stride, 0);
    double h = 1. / steps_;
    for (int i = 0; i < nodes; i++) {
      S_host[0 * stride + i] = (1 - h * i);
      S_host[1 * stride + i] = h * i;
    }

    auto nbytes = S_host.size() * sizeof(T);

    SMESH_CUDA_CHECK(cudaMalloc((void **)&data, nbytes));
    SMESH_CUDA_CHECK(
        cudaMemcpy(data, S_host.data(), nbytes, cudaMemcpyHostToDevice));

    return SMESH_SUCCESS;
  }

  bool matches(const int steps_, const int padding_) const {
    return data && steps == steps_ && padding == padding_;
  }

  ~ShapeInterpolation() {
    // Only the pool's array is destroyed, at exit, where chipStar faults on a free (smesh_context.hpp).
#if !defined(__HIP_PLATFORM_SPIRV__)
    destroy();
#endif
  }

  void destroy() {
    if (data) {
      cudaFree(data);
      data = nullptr;
    }
  }
};

template <typename T> class ShapeInterpolationPool {
public:
  static ShapeInterpolation<T> *get(const int steps, const int padding) {
    std::lock_guard<std::mutex> lock(mutex());
#if defined(__HIP_PLATFORM_SPIRV__)
    // Released at the context's teardown under chipStar (smesh_context.hpp), not at exit.
    static const bool released_at_teardown = (at_context_teardown(&ShapeInterpolationPool<T>::destroy), true);
    (void)released_at_teardown;
#endif

    ShapeInterpolation<T> *empty_slot = nullptr;
    for (int i = 0; i < capacity(); ++i) {
      auto &entry = entries()[i];
      if (entry.matches(steps, padding)) {
        return &entry;
      }

      if (!entry.data && !empty_slot) {
        empty_slot = &entry;
      }
    }

    if (!empty_slot) {
      SMESH_ERROR("ShapeInterpolationPool capacity exceeded for steps=%d padding=%d\n",
                  steps, padding);
      return nullptr;
    }

#if defined(__HIP_PLATFORM_SPIRV__)
    // Only while a context will release it (require_context_teardown), else a loud failure.
    require_context_teardown("smesh ssquad4 restriction: ShapeInterpolationPool");
#endif
    if (empty_slot->init(steps, padding) != SMESH_SUCCESS) {
      return nullptr;
    }

    return empty_slot;
  }

  static void destroy() {
    std::lock_guard<std::mutex> lock(mutex());
    for (int i = 0; i < capacity(); ++i) {
      entries()[i].destroy();
    }
  }

private:
  static constexpr int capacity() { return 64; }

  static ShapeInterpolation<T> *entries() {
    static ShapeInterpolation<T> pool[capacity()];
    return pool;
  }

  static std::mutex &mutex() {
    static std::mutex m;
    return m;
  }
};

} // namespace

template <typename From, typename To>
__global__ void cu_ssquad4_restrict_kernel(
    const ptrdiff_t nelements,
    // const ptrdiff_t                     stride,
    const int from_level, const int from_level_stride,
    idx_t **const SMESH_RESTRICT from_elements,
    const uint16_t *const SMESH_RESTRICT from_element_to_node_incidence_count,
    const int to_level, const int to_level_stride,
    idx_t **const SMESH_RESTRICT to_elements, const To *const SMESH_RESTRICT S,
    const int vec_size, const ptrdiff_t from_stride,
    const From *const SMESH_RESTRICT from, const ptrdiff_t to_stride,
    To *const SMESH_RESTRICT to) {
  static_assert(TILE_SIZE == 4,
                "This only works with tile size 4 because the implementation "
                "assumes a fixed tile size for shared memory "
                "layout and indexing.");

  // Unsigned char necessary for multiple template instantiations of this kernel
  extern __shared__ unsigned char cu_buff[];

  const int step_factor = from_level / to_level;

  // Tile number in group
  const int tile = threadIdx.x >> 2;
  const int n_tiles = blockDim.x >> 2;
  const int sub_idx = threadIdx.x & 0x3;

  From *in = (From *)&cu_buff[tile * TILE_SIZE * sizeof(From)];

  // hex8 idx
  const int xi = sub_idx & 0x1;
  const int yi = (sub_idx >> 1) & 0x1;

  assert(n_tiles * TILE_SIZE == blockDim.x);

  // // 1 macro element per tile
  const ptrdiff_t e = blockIdx.x * n_tiles + tile;
  const int from_even = is_even(from_level);
  const int to_nloops = to_level + from_even;

  // Add padding (Make sure that S has the correct padding)
  const int S_stride = step_factor + 1 + from_even;

  // // Vector loop
  for (int d = 0; d < vec_size; d++) {
    // loop on all TO micro elements

    for (int to_yi = 0; to_yi < to_nloops; to_yi++) {
      for (int to_xi = 0; to_xi < to_nloops; to_xi++) {
        // Attention: parallelism in tile using xi, yi, zi
        To acc = 0;

        const int y_start = to_yi * step_factor;
        const int x_start = to_xi * step_factor;

        const int y_odd = is_odd(y_start);
        const int x_odd = is_odd(x_start);

        // Figure out local index range

        const int y_end = (y_start == to_level ? 1 : step_factor) + y_odd;
        const int x_end = (x_start == to_level ? 1 : step_factor) + x_odd;

        for (int from_yi = y_odd; from_yi < y_end; from_yi += 2) {
          for (int from_xi = x_odd; from_xi < x_end; from_xi += 2) {
            // Parallel read from global mem on 4 fine nodes
            {
              const int yy = y_start + from_yi;
              const int xx = x_start + from_xi;

              const int off_from_yi = (yy + yi);
              const int off_from_xi = (xx + xi);

              const bool from_exists = e < nelements && // Check element exists
                                       off_from_yi <= from_level && //
                                       off_from_xi <= from_level;

              __syncwarp();
              if (from_exists) {
                const int idx_from =
                    cu_ssquad4_lidx(from_level * from_level_stride,
                                    off_from_xi * from_level_stride,
                                    off_from_yi * from_level_stride);

                const ptrdiff_t gidx = from_elements[idx_from][e];
                const ptrdiff_t idx = (gidx * vec_size + d) * from_stride;
                in[sub_idx] =
                    from[idx] / from_element_to_node_incidence_count[gidx];
              } else {
                in[sub_idx] = 0;
              }
              __syncwarp();
            }

            const To *const Sy = &S[yi * S_stride + from_yi];
            const To *const Sx = &S[xi * S_stride + from_xi];

            for (int dy = 0; dy < 2; dy++) {
              const int rrdy = ROUND_ROBIN_2(dy, yi);
              for (int dx = 0; dx < 2; dx++) {
                const int rrdx = ROUND_ROBIN_2(dx, xi);
                // No bank conflicts due to round robin for single precision
                const To c = in[rrdy * 2 + rrdx];
                const To f = Sx[rrdx] * Sy[rrdy];
                assert(f >= 0);
                assert(f <= 1);
                acc += c * f;
              }
            }
          }
        }

        // Parallel accumulate on 4 coarse nodes
        const int off_to_yi = to_yi + yi;
        const int off_to_xi = to_xi + xi;

        const bool exists = e < nelements &&         // Check element exists
                            off_to_yi <= to_level && //
                            off_to_xi <= to_level;
        if (exists) {
          const int idx_to = cu_ssquad4_lidx(to_level * to_level_stride,
                                             off_to_xi * to_level_stride,
                                             off_to_yi * to_level_stride);

          const ptrdiff_t gidx = to_elements[idx_to][e];
          const ptrdiff_t idx = (gidx * vec_size + d) * to_stride;
          // printf("[%d] tile=%d/%d sub_idx=%d e=%ld (%d %d) -> %ld) ::> %g\n",
          // threadIdx.x, tile, n_tiles, sub_idx, e, xi, yi, idx, acc);
          atomicAdd(&to[idx], acc);
        }
      }
    }
  }
}

template <typename From, typename To>
int cu_ssquad4_restrict_tpl(
    const ptrdiff_t nelements,
    // const ptrdiff_t                     stride,
    const int from_level, const int from_level_stride,
    idx_t **const SMESH_RESTRICT from_elements,
    const uint16_t *const SMESH_RESTRICT from_element_to_node_incidence_count,
    const int to_level, const int to_level_stride,
    idx_t **const SMESH_RESTRICT to_elements, const int vec_size,
    const ptrdiff_t from_stride, const From *const SMESH_RESTRICT from,
    const ptrdiff_t to_stride, To *const SMESH_RESTRICT to, void *stream) {
  SMESH_DEBUG_SYNCHRONIZE();

  // Hand tuned
  int block_size = 128;
#ifdef SMESH_USE_OCCUPANCY_MAX_POTENTIAL
  {
    int min_grid_size;
    cudaOccupancyMaxPotentialBlockSize(&min_grid_size, &block_size,
                                       cu_ssquad4_restrict_kernel<From, To>, 0,
                                       0);
  }
#endif // SMESH_USE_OCCUPANCY_MAX_POTENTIAL

  ptrdiff_t n_blocks =
      MAX(ptrdiff_t(1),
          (nelements + block_size / TILE_SIZE - 1) / (block_size / TILE_SIZE));

  auto S =
      ShapeInterpolationPool<To>::get(from_level / to_level, from_level % 2 == 0);
  if (!S) {
    return SMESH_FAILURE;
  }

  size_t shared_mem_size = block_size * sizeof(From);

  cu_ssquad4_restrict_kernel<From, To>
          <<<n_blocks, block_size, shared_mem_size, (cudaStream_t)stream>>>(nelements,
                                                                            // stride,
                                                                            from_level,
                                                                            from_level_stride,
                                                                            from_elements,
                                                                            from_element_to_node_incidence_count,
                                                                            to_level,
                                                                            to_level_stride,
                                                                            to_elements,
                                                                            S->data,
                                                                            vec_size,
                                                                            from_stride,
                                                                            from,
                                                                            to_stride,
                                                                            to);

  SMESH_CHECK_LAUNCH(stream);
  return SMESH_SUCCESS;
}

int cu_ssquad4_restrict(
    const ptrdiff_t nelements,
    // const ptrdiff_t                     stride,
    const int from_level, const int from_level_stride,
    idx_t **const SMESH_RESTRICT from_elements,
    const uint16_t *const SMESH_RESTRICT from_element_to_node_incidence_count,
    const int to_level, const int to_level_stride,
    idx_t **const SMESH_RESTRICT to_elements, const int vec_size,
    const enum PrimitiveType from_type, const ptrdiff_t from_stride,
    const void *const SMESH_RESTRICT from, const enum PrimitiveType to_type,
    const ptrdiff_t to_stride, void *const SMESH_RESTRICT to, void *stream) {
  assert(from_type == to_type && "TODO mixed types!");
  if (from_type != to_type) {
    SMESH_ERROR("cu_ssquad4_restrict requires matching from/to types (%s != %s)\n",
                to_string(from_type), to_string(to_type));
    return SMESH_FAILURE;
  }

  if (from_level <= 0 || to_level <= 0 || from_level % to_level != 0) {
    SMESH_ERROR("cu_ssquad4_restrict requires positive nested levels with "
                "from_level %% to_level == 0 (from=%d, to=%d)\n",
                from_level, to_level);
    return SMESH_FAILURE;
  }

  if (from_level_stride <= 0 || to_level_stride <= 0 || vec_size <= 0) {
    SMESH_ERROR("cu_ssquad4_restrict requires positive strides and vec_size "
                "(from_level_stride=%d, to_level_stride=%d, vec_size=%d)\n",
                from_level_stride, to_level_stride, vec_size);
    return SMESH_FAILURE;
  }

  switch (from_type) {
  case SMESH_DEFAULT: {
    return cu_ssquad4_restrict_tpl<real_t, real_t>(
        nelements,
        // stride,
        from_level, from_level_stride, from_elements,
        from_element_to_node_incidence_count, to_level, to_level_stride,
        to_elements, vec_size, from_stride, (real_t *)from, to_stride,
        (real_t *)to, stream);
  }
  case SMESH_FLOAT32: {
    return cu_ssquad4_restrict_tpl<float, float>(
        nelements,
        // stride,
        from_level, from_level_stride, from_elements,
        from_element_to_node_incidence_count, to_level, to_level_stride,
        to_elements, vec_size, from_stride, (float *)from, to_stride,
        (float *)to, stream);
  }
  case SMESH_FLOAT64: {
    return cu_ssquad4_restrict_tpl<double, double>(
        nelements,
        // stride,
        from_level, from_level_stride, from_elements,
        from_element_to_node_incidence_count, to_level, to_level_stride,
        to_elements, vec_size, from_stride, (double *)from, to_stride,
        (double *)to, stream);
  }

  default: {
    SMESH_ERROR("[Error]  cu_ssquad4_prolongate: not implemented for type "
                "%s "
                "(code %d)\n",
                to_string(from_type), from_type);
    assert(0);
    return SMESH_FAILURE;
  }
  }
}

} // namespace smesh
