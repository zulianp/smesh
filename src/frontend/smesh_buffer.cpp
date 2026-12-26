#include "smesh_buffer.impl.hpp"

namespace smesh {

    BaseBuffer::BaseBuffer(const size_t                n,
                           const PrimitiveType         type,
                           void *const                 ptr,
                           std::function<void(void *)> destroy,
                           MemorySpace                 mem_space)
        : n_(n), type_(type), ptr_(ptr), destroy_(destroy), mem_space_(mem_space) {}

    BaseBuffer::~BaseBuffer() {
        if (destroy_) {
            destroy_((void *)ptr_);
        }
    }

    void       *BaseBuffer::void_data() { return ptr_; }
    const void *BaseBuffer::void_data() const { return ptr_; }

    template class Buffer<f16>;
    template class Buffer<f32>;
    template class Buffer<f64>;
    template class Buffer<const f32>;
    template class Buffer<const f64>;

    template class Buffer<i8>;
    template class Buffer<i16>;
    template class Buffer<i32>;
    template class Buffer<i64>;

    template class Buffer<u8>;
    template class Buffer<u16>;
    template class Buffer<u32>;
    template class Buffer<u64>;

    template class Buffer<char>;

#define SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(T)                                   \
    template std::shared_ptr<Buffer<T>> create_host_buffer<T>(const size_t);      \
    template std::shared_ptr<Buffer<T>> manage_host_buffer<T>(const size_t, T *); \
    template std::shared_ptr<Buffer<T>> view<T>(const std::shared_ptr<Buffer<T>> &, const size_t, const size_t)

    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(f16);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(f32);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(f64);

    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(i8);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(i16);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(i32);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(i64);

    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(u8);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(u16);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(u32);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(u64);

    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(char);
    // SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(ptrdiff_t);

#if defined(__clang__)
    // not valid at namespace scope for template instantiations
    template class Buffer<long>;
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D(long);
#endif

#undef SMESH_EXPLICIT_INSTANTIATE_BUFFER_1D

#define SMESH_EXPLICIT_INSTANTIATE_BUFFER_2D(T)                                                                                 \
    template class Buffer<T *>;                                                                                                 \
    template std::shared_ptr<Buffer<T *>> create_host_buffer<T>(const size_t, const size_t);                                    \
    template std::shared_ptr<Buffer<T *>> create_host_buffer_fake_SoA<T>(const size_t, const size_t);                           \
    template std::shared_ptr<Buffer<T *>> convert_host_buffer_to_fake_SoA<T>(const size_t, const std::shared_ptr<Buffer<T>> &); \
    template std::shared_ptr<Buffer<T *>> manage_host_buffer<T>(const size_t, const size_t, T **);                              \
    template std::shared_ptr<Buffer<T *>> view<T>(                                                                              \
            const std::shared_ptr<Buffer<T *>> &, const size_t, const size_t, const size_t, const size_t);                      \
    template std::shared_ptr<Buffer<T>>   sub<T>(const std::shared_ptr<Buffer<T *>> &, const size_t);                           \
    template std::shared_ptr<Buffer<T *>> copy<T>(const std::shared_ptr<Buffer<T *>> &);                                        \
    template std::shared_ptr<Buffer<T *>> zeros_like<T>(const std::shared_ptr<Buffer<T *>> &);                                  \
    template std::shared_ptr<Buffer<T>>   soa_to_aos<T>(                                                                        \
            const size_t in_stride0, const size_t in_stride1, const std::shared_ptr<Buffer<T *>> &in)
    // TODO: add missing explicit instantiations

    SMESH_EXPLICIT_INSTANTIATE_BUFFER_2D(f16);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_2D(f32);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_2D(f64);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_2D(i32);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_2D(i64);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_2D(i16);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_2D(u8);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_2D(u16);

#undef SMESH_EXPLICIT_INSTANTIATE_BUFFER_2D

#define SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(O, I)                                                     \
    template std::shared_ptr<Buffer<O>>   astype<O, I>(const std::shared_ptr<Buffer<I>> &, const bool); \
    template std::shared_ptr<Buffer<O *>> astype<O, I>(const std::shared_ptr<Buffer<I *>> &, const bool)

// Same-type astype is a distinct overload (the converting one is disabled when the
// types match) and needs instantiating too, otherwise astype<T>(Buffer<T>) fails to
// link from any translation unit that does not include the impl header.
#define SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE_SAME(O)                                            \
    template std::shared_ptr<Buffer<O>>   astype<O>(const std::shared_ptr<Buffer<O>> &, const bool); \
    template std::shared_ptr<Buffer<O *>> astype<O>(const std::shared_ptr<Buffer<O *>> &, const bool)

    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE_SAME(f16);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE_SAME(f32);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE_SAME(f64);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE_SAME(u8);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE_SAME(u16);

#undef SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE_SAME

    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(f16, f64);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(f64, f16);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(f64, f32);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(f32, f64);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(f32, f16);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(f16, f32);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(f32, u8);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(f32, u16);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(f64, u8);
    SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE(f64, u16);

#undef SMESH_EXPLICIT_INSTANTIATE_BUFFER_ASTYPE

    template std::shared_ptr<Buffer<void>> Buffer<void>::make_empty();
    template std::shared_ptr<Buffer<void>> Buffer<void>::own(const size_t                n,
                                                             void                       *x,
                                                             std::function<void(void *)> destroy,
                                                             enum MemorySpace            mem_space);
    template Buffer<void *>::~Buffer();
    template void       **Buffer<void *>::data();
    template void *const *Buffer<void *>::data() const;
    template void        *Buffer<void>::data();
}  // namespace smesh
